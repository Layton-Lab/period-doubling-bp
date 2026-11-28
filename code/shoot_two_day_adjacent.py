"""Shoot a two-day orbit at a sequence of renal peak times (natural continuation in phi_R)
and report nocturnal dips against the mean of the two adjacent daytimes.

Run from the Code directory, for example:
  export OPENBLAS_NUM_THREADS=1 PYTHONPATH=code
  python code/shoot_two_day_adjacent.py --vascular 14 --seed runs_fig3/wave_12_14_1_1_initial.npz \
      --phases 13 14 15 15.5 16 16.02 16.03 --report 16 16.02 16.03 --output runs_two_day/from12.csv
The seed file holds a 'wave' array whose rows 0 and 288 are two successive midnight states.
"""
import argparse, csv
from pathlib import Path
import numpy as np
from scipy.optimize import root

STEP, N = 5, 288

def dips(pressure):
    """pressure: MAP sampled every 5 min over exactly two days (577 samples, closed). Returns (adjacent, own-day)."""
    period = 2
    ext = np.concatenate([pressure[:-1]]*3 + [pressure[:1]])
    wake = [np.trapezoid(ext[j*N+72:j*N+265], dx=STEP)/960 for j in range(period+1)]
    night = [np.trapezoid(ext[j*N+264:(j+1)*N+73], dx=STEP)/480 for j in range(period)]
    adjacent = [100*(1-night[j]/(0.5*(wake[j]+wake[j+1]))) for j in range(period)]
    own = []
    for j in range(period):
        day = pressure[j*N:(j+1)*N+1]
        w = np.trapezoid(day[72:265], dx=STEP)/960
        n = (np.trapezoid(day[:73], dx=STEP)+np.trapezoid(day[264:], dx=STEP))/480
        own.append(100*(1-n/w))
    return adjacent, own

def main():
    from diagnose_phase import setup
    ap = argparse.ArgumentParser()
    ap.add_argument('--vascular', type=float, default=14)
    ap.add_argument('--na', type=float, default=1.0)
    ap.add_argument('--r', type=float, default=1.0)
    ap.add_argument('--seed', type=Path, required=True)
    ap.add_argument('--phases', type=float, nargs='+', required=True)
    ap.add_argument('--report', type=float, nargs='*', default=None, help='phases at which to compute dips and multipliers (default: all)')
    ap.add_argument('--tol', type=float, default=1e-10)
    ap.add_argument('--output', type=Path, required=True)
    a = ap.parse_args()
    _, change, n, make, solve = setup()
    inverse = np.linalg.inv(change)
    wave = np.load(a.seed)['wave']
    scaled = (change @ wave[[0, 288]].T).T
    z = scaled[:, n:]
    day = make('day', np.array([1440]), a.tol, a.tol*.01, 10)
    orbit = make('orbit', np.arange(0, 2881, STEP), a.tol, a.tol*.01, 10)
    def daily(u, phase, node):
        p = [phase, a.vascular, a.na, a.r, .08, .12, 0]
        return (change @ solve(day, inverse @ np.r_[u, z[node]], p)[-1])[:n]
    def jac(u, phase, node):
        h = 1e-5
        return np.column_stack([(daily(u+h*e, phase, node)-daily(u-h*e, phase, node))/(2*h) for e in np.eye(n)])
    v = np.r_[scaled[0, :n], scaled[1, :n]]
    a.output.parent.mkdir(parents=True, exist_ok=True)
    with a.output.open('w', newline='') as f:
        w = csv.writer(f)
        w.writerow(['phase_R', 'residual', 'spectral_radius', 'dip_adj_1', 'dip_adj_2', 'dip_own_1', 'dip_own_2', 'daily_gap'])
        for phase in a.phases:
            res = lambda v: np.r_[daily(v[:n], phase, 0)-v[n:], daily(v[n:], phase, 1)-v[:n]]
            sol = root(res, v, options={'eps': 4e-12, 'xtol': 1e-9, 'maxfev': 200})
            err = np.linalg.norm(res(sol.x), np.inf)
            gap = np.linalg.norm(sol.x[:n]-sol.x[n:])
            print(f'phase {phase:g}: residual {err:.2e}, gap between the two midnight states {gap:.4f}', flush=True)
            if err > 1e-7 or gap < 1e-3:
                print('  not a converged two-day orbit; stopping', flush=True); break
            v = sol.x
            if a.report is not None and all(abs(phase-x) > 1e-9 for x in a.report):
                continue
            p = [phase, a.vascular, a.na, a.r, .08, .12, 0]
            tr = solve(orbit, inverse @ np.r_[v[:n], z[0]], p)
            adj, own = dips(tr[:, 41])
            rho = max(abs(np.linalg.eigvals(jac(v[n:], phase, 1) @ jac(v[:n], phase, 0))))
            w.writerow([phase, f'{err:.3e}', f'{rho:.6f}', *[f'{x:.6f}' for x in adj+own], f'{gap:.6f}']); f.flush()
            print(f'  rho {rho:.5f}  adjacent dips {adj[0]:.3f} {adj[1]:.3f}   own-day dips {own[0]:.3f} {own[1]:.3f}', flush=True)

if __name__ == '__main__':
    main()
