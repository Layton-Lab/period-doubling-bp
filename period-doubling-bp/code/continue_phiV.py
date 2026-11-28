"""Pseudo-arclength continuation of a two-cycle of the daily map in the reabsorption
multiplier r, for arbitrary renal and vascular peak times.

Run from the Code directory:
  export OPENBLAS_NUM_THREADS=1 PYTHONPATH=code
  python code/continue_phiV.py --vascular 16 --seed runs_phiV/wave_4_16_1.5_1.02_initial.npz \
      --r0 1.02 --direction 1 --output runs_cont/phiV16_up.csv
The seed file holds a 'wave' array whose rows 0 and 288 are two successive midnight states.
"""
import argparse
import numpy as np
from scipy.optimize import root

PSCALE = .01  # r = r0 + PSCALE*s, s the last coordinate of the unknown


def arclength(residual, v0, n, direction, step, count, accept, tol=2e-8, first_ds=.02, initial=None):
    """Continue solutions of residual(v)=0, v=(x,y,s). Returns the list of points."""
    def correct(guess, extra):
        eq = lambda v: np.r_[residual(v), extra(v)]
        sol = root(eq, guess, options={'eps': 4e-12, 'xtol': 1e-9, 'maxfev': 140})
        return sol.x, np.linalg.norm(eq(sol.x), np.inf)
    if initial is not None:
        points = [np.array(p) for p in initial]
    else:
        v, err = correct(v0, lambda v: v[-1])
        if err > 1e-7:
            raise RuntimeError(f'seed does not close: residual {err:g}')
        points = [v]
        s1 = direction*first_ds
        guess = v.copy(); guess[-1] = s1
        v, err = correct(guess, lambda v: v[-1]-s1)
        if err > 1e-7:
            raise RuntimeError(f'second point does not close: residual {err:g}')
        points.append(v)
    h = 3e-6
    def numjac(v, base):
        return np.column_stack([(residual(v+h*e)-base)/h for e in np.eye(len(v))])
    jac, failures = None, 0
    while len(points) < count:
        tangent = points[-1]-points[-2]; tangent /= np.linalg.norm(tangent)
        guess = points[-1]+step*tangent
        v = guess.copy(); res = residual(v)
        if jac is None:
            jac = numjac(v, res)
        for iteration in range(12):
            f = np.r_[res, np.dot(v-guess, tangent)]
            if np.linalg.norm(f, np.inf) < tol:
                break
            move = np.linalg.solve(np.vstack((jac, tangent)), -f)
            if np.linalg.norm(move) > 1.2*step:
                break
            vv = v+move; rr = residual(vv)
            jac += np.outer(rr-res-jac@move, move)/np.dot(move, move)
            v, res = vv, rr
        err = np.linalg.norm(np.r_[res, np.dot(v-guess, tangent)], np.inf)
        if err > tol or np.linalg.norm(v-guess) > step or np.linalg.norm(v[:n]-v[n:2*n]) < 1e-4:
            failures += 1; jac = None
            if failures >= 2:
                step *= .5
            if step < 1e-4:
                print('step too small; stopping', flush=True); break
            continue
        points.append(v); failures = 0
        print(len(points), f'{v[-1]:.6f}', np.linalg.norm(v[:n]-v[n:2*n]), err, flush=True)
        if iteration < 6:
            step = min(step*1.2, args_step_max[0])
        if not accept(v):
            break
    return points

args_step_max = [.05]

def main():
    from pathlib import Path
    import csv
    from diagnose_phase import setup
    ap = argparse.ArgumentParser()
    ap.add_argument('--renal', type=float, default=4)
    ap.add_argument('--vascular', type=float, required=True)
    ap.add_argument('--na', type=float, default=1.5)
    ap.add_argument('--seed', type=Path, required=True)
    ap.add_argument('--r0', type=float, required=True)
    ap.add_argument('--direction', type=int, choices=(-1, 1), default=1)
    ap.add_argument('--step', type=float, default=.05)
    ap.add_argument('--count', type=int, default=80)
    ap.add_argument('--rlo', type=float, default=.90)
    ap.add_argument('--rhi', type=float, default=1.10)
    ap.add_argument('--tol', type=float, default=1e-10)
    ap.add_argument('--resume', type=Path, help='npz from an earlier run with the same --seed and --r0; continues from its last points')
    ap.add_argument('--output', type=Path, required=True)
    a = ap.parse_args()
    args_step_max[0] = a.step
    _, change, n, make, solve = setup()
    inverse = np.linalg.inv(change)
    wave = np.load(a.seed)['wave']
    scaled = (change @ wave[[0, 288]].T).T
    z = scaled[:, n:]
    integrator = make('daily', np.array([1440]), a.tol, a.tol*.01, 10)
    rr = lambda v: a.r0+PSCALE*v[-1]
    def daily(u, r, node):
        p = [a.renal, a.vascular, a.na, r, .08, .12, 0]
        end = solve(integrator, inverse @ np.r_[u, z[node]], p)[-1]
        return (change @ end)[:n]
    def residual(v):
        x, y, r = v[:n], v[n:2*n], rr(v)
        return np.r_[daily(x, r, 0)-y, daily(y, r, 1)-x]
    v0 = np.r_[scaled[0, :n], scaled[1, :n], 0.]
    accept = lambda v: a.rlo < rr(v) < a.rhi
    initial = list(np.load(a.resume)['points']) if a.resume else None
    pts = arclength(residual, v0, n, a.direction, a.step, a.count, accept, initial=initial)
    a.output.parent.mkdir(parents=True, exist_ok=True)
    def jac(u, r, node):
        h = 1e-5
        return np.column_stack([(daily(u+h*e, r, node)-daily(u-h*e, r, node))/(2*h) for e in np.eye(n)])
    with a.output.open('w', newline='') as f:
        w = csv.writer(f)
        w.writerow(['r', 'A_Na_mmol', 'scaled_gap', 'spectral_radius', 'lead_real', 'lead_imag'])
        for v in pts:
            r = rr(v); x, y = v[:n], v[n:2*n]
            m = np.linalg.eigvals(jac(y, r, 1) @ jac(x, r, 0))
            k = np.argmax(abs(m))
            delta = inverse[:, :n] @ (x-y)
            w.writerow([f'{r:.8f}', f'{abs(delta[50]):.4f}', f'{np.linalg.norm(x-y):.6f}', f'{abs(m[k]):.6f}', f'{m[k].real:.6f}', f'{m[k].imag:.6f}'])
            f.flush()
            print(f'r={r:.6f} A_Na={abs(delta[50]):.2f} rho={abs(m[k]):.5f}', flush=True)
    np.savez(a.output.with_suffix('.npz'), points=np.array(pts), r=np.array([rr(v) for v in pts]), z=z)

if __name__ == '__main__':
    main()
