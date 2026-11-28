"""Shoot daily and two-day periodic orbits as renal timing varies."""
import csv
from pathlib import Path

import numpy as np
from scipy.optimize import brentq, root

from diagnose_phase import setup

start, change, n, make_integrator, solve = setup()
grid = np.arange(0,5761,5)
inverse = np.linalg.inv(change)

def dip(trace):
    pressure = trace[:, 41]
    wake = np.trapezoid(pressure[72:265], dx=5) / 960
    night = (np.trapezoid(pressure[:73], dx=5) + np.trapezoid(pressure[264:], dx=5)) / 480
    return 100 * (1 - night/wake)

def mapping(phase, seed):
    z = (change @ seed)[n:]
    p = [phase,args.vascular,1,1,.08]

    def P(u):
        end = solve(day, inverse @ np.r_[u,z], p)[-1]
        return (change @ end)[:n]
    return P, z, p

def jacobian(P, u):
    step = args.fd_step
    I = np.eye(n)
    return np.column_stack([(P(u+step*e)-P(u-step*e))/(2*step) for e in I])

def shoot(phase, seed, period):
    P, z, p = mapping(phase, seed)
    def Q(u):
        for _ in range(period):
            u = P(u)
        return u
    u0 = (change @ seed)[:n]
    res = root(lambda u: Q(u)-u, u0, options={'xtol':1e-8,'eps':1e-10})
    err = np.linalg.norm(Q(res.x)-res.x,np.inf)
    if err > 1e-7:
        raise RuntimeError(f'Shooting residual {err:g} at phase {phase:g}')
    u = res.x
    first = P(u)
    A = jacobian(P,u)
    B = A
    node = first
    for _ in range(1,period):
        B = jacobian(P,node) @ B
        node = P(node)
    eig = np.linalg.eigvals(B)
    flip = min((e for e in eig if abs(e.imag)<1e-5),key=lambda e:e.real)
    print("Multipliers:",eig[np.argsort(-abs(eig))],flush=True)
    radius = max(abs(eig))
    other_radius = max(abs(np.delete(eig,np.argmin(abs(eig-flip)))))
    v = inverse @ np.r_[u,z]
    trace = solve(orbit,v,p)
    gap = np.linalg.norm(first-u,np.inf)
    map_gap = max(abs(trace[:289,41]-trace[288:577,41]))
    row = [phase, period, err, radius, flip.real, flip.imag, other_radius, gap,
           map_gap,dip(trace[:289]),dip(trace[288:577]),dip(trace[576:865]),dip(trace[864:1153])]
    return row, trace[0], trace

def log(writer, f, row):
    writer.writerow(row)
    f.flush()
    print(np.round(row,8), flush=True)

columns = ['RenalPhase','PeriodDays','ShootingResidual','SpectralRadius',
           'MostNegativeRealModeReal','MostNegativeRealModeImag','OtherRadius',
           'DailyStateGap','DailyMAPGap','DipDay1','DipDay2','DipDay3','DipDay4']
seed1 = start
seed2 = start

import argparse
parser = argparse.ArgumentParser(description=__doc__)
parser.add_argument('phase', type=float)
parser.add_argument('--vascular',type=float,default=14)
parser.add_argument('--output',type=Path,required=True)
parser.add_argument('--period', type=int, choices=[4], default=1)
parser.add_argument('--accuracy', type=int, default=8)
parser.add_argument('--fd-step', type=float, default=1e-5)
parser.add_argument('--settle', action='store_true')
parser.add_argument('--seed', type=Path)
parser.add_argument('--bracket-right', type=float)
args = parser.parse_args()
day = make_integrator('day', np.array([1440]), 10.**-args.accuracy,
                      10.**(-args.accuracy-2), 15)
orbit = make_integrator('orbit', grid, 10.**-args.accuracy,
                        10.**(-args.accuracy-2), 15)
out = args.output
out.mkdir(exist_ok=True)
seed = np.load(args.seed) if args.seed else start
if args.seed and args.seed.suffix=='.npz':
    seed=seed['wave'][-1]
if args.settle:
    settle = make_integrator('settle',np.array([1440*28]),1e-7,1e-9,20)
    for _ in range(16):
        seed = solve(settle,seed,[args.phase,args.vascular,1,1,.08])[-1]

if args.bracket_right is not None:
    if args.period != 1:
        parser.error('A flip bracket requires the daily orbit.')
    path = out/f'bracket_{args.phase:g}_{args.bracket_right:g}.csv'
    with path.open('w',newline='') as file:
        writer = csv.writer(file)
        writer.writerow(columns)
        def crossing(phase):
            global seed
            row,seed,_ = shoot(phase,seed,1)
            log(writer,file,row)
            return row[4]+1
        critical = brentq(crossing,args.phase,args.bracket_right,xtol=5e-4)
        print('Estimated crossing:',critical,flush=True)
        crossing(critical)
else:
    row,state,trace=shoot(args.phase,seed,args.period)
    path=out/f'point_{args.phase:g}_{args.vascular:g}_{args.period}'
    np.save(str(path)+'_state.npy',state)
    np.savez_compressed(str(path)+'_trace.npz',trace=trace)
    np.savetxt(str(path)+'.csv',[row],delimiter=',',header=','.join(columns),comments='')
    print(row,flush=True)
