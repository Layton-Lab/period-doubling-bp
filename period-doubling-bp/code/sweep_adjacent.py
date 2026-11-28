"""As sweep.py, with dips_adjacent: each 22:00-06:00 night against the mean of its two adjacent daytimes."""
import argparse
from concurrent.futures import ProcessPoolExecutor
import csv
from pathlib import Path

import numpy as np

from diagnose_phase import setup

PERIODS = (1, 2, 3, 4, 5, 6, 7, 8)
MINUTES = 1440
STEP = 5
N = MINUTES // STEP
BLOCK = 28
FIELDNAMES = ['renal', 'vascular', 'na', 'reab', 'accuracy', 'seed', 'status',
              'period', 'days', 'dip_min', 'dip_max', 'dip_mean',
              'nights_ge_10', 'MAP_recurrence', 'state_recurrence',
              'relative_Na_imbalance', 'Na_change_min', 'Na_change_max',
              'dips', 'dips_adjacent', 'error']

def init_worker(accuracy):
    global start, integrate, solve
    start, _, _, make_integrator, solve = setup()
    sample = np.arange((BLOCK-16)*MINUTES, BLOCK*MINUTES+1, STEP)
    integrate = make_integrator('sweep', sample, 10.**-accuracy, 10.**(-accuracy-2), 45)

def characterize(trace):
    for period in PERIODS:
        length = period*N+1
        now = trace[-length:]
        previous = trace[-(2*length-1):-length+1]
        delta = abs(now-previous)
        map_error = np.max(delta[:,41])
        state_error = np.max(delta/np.maximum(1,abs(now)))
        net = np.trapezoid(now[:,27]-now[:,26], dx=STEP)
        intake = np.trapezoid(now[:,27],dx=STEP)
        relative_balance = abs(net)/abs(intake)
        if map_error > .01 or state_error > 1e-3 or relative_balance > 5e-4:
            continue
        dips, sodium_change = [], []
        for j in range(period):
            day = now[j*N:(j+1)*N+1]
            map_ = day[:,41]
            wake = np.trapezoid(map_[72:265],dx=STEP)/960
            night = (np.trapezoid(map_[:73],dx=STEP)+np.trapezoid(map_[264:],dx=STEP))/480
            dips.append(100*(1-night/wake))
            sodium_change.append(day[-1,50]-day[0,50])
        pressure = now[:,41]
        ext = np.concatenate([pressure[:-1]]*3 + [pressure[:1]])
        wake_means = [np.trapezoid(ext[j*N+72:j*N+265],dx=STEP)/960 for j in range(period+1)]
        nights = [np.trapezoid(ext[j*N+264:(j+1)*N+73],dx=STEP)/480 for j in range(period)]
        adjacent = [100*(1-nights[j]/(0.5*(wake_means[j]+wake_means[j+1]))) for j in range(period)]
        return dict(period=period,dip_min=min(dips),dip_max=max(dips),
                    dip_mean=np.mean(dips),nights_ge_10=sum(d>=10 for d in dips),
                    MAP_recurrence=map_error,state_recurrence=state_error,
                    relative_Na_imbalance=relative_balance,
                    Na_change_min=min(sodium_change),Na_change_max=max(sodium_change),
                    dips=';'.join(f'{d:.8f}' for d in dips),
                    dips_adjacent=';'.join(f'{d:.8f}' for d in adjacent)), now
    return None, None

def simulate(task):
    renal, vascular, na, reab, accuracy, seed_path, label, max_blocks, amp, va, sleep = task
    seed = np.load(seed_path) if seed_path else start.copy()
    p = [renal, vascular, na, reab, amp, va, sleep]
    row = dict(renal=renal,vascular=vascular,na=na,reab=reab,accuracy=accuracy,seed=label)
    candidate = None
    for block in range(1,max_blocks+1):
        try:
            trace = solve(integrate,seed,p)
        except (RuntimeError, ValueError) as exc:
            return dict(row,status='solver_error',days=(block-1)*BLOCK,error=str(exc)), None
        seed = trace[-1]
        result, wave = characterize(trace)
        if result is not None and candidate is not None:
            same_period = result['period'] == candidate['period']
            same_dips = abs(result['dip_min']-candidate['dip_min'])<=.02 and abs(result['dip_max']-candidate['dip_max'])<=.02
            if same_period and same_dips:
                return dict(row,status='converged',days=block*BLOCK,**result), wave
        candidate = result
    return dict(row,status='unresolved',days=max_blocks*BLOCK), trace[-2*N-1:]

def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--tasks',type=Path,required=True)
    parser.add_argument('--output',type=Path,required=True)
    parser.add_argument('--accuracy',type=int,default=7)
    parser.add_argument('--workers',type=int,default=8)
    parser.add_argument('--blocks',type=int,default=32)
    parser.add_argument('--amp',type=float,default=.06,help='tubular amplitude (sleep-wake model .06; main model .08)')
    parser.add_argument('--va',type=float,default=.13,help='vascular amplitude (sleep-wake model .13; main model .12)')
    parser.add_argument('--sleep',type=float,default=1.,help='sleep scale (1 = sleep-wake model; 0 = no sleep terms)')
    args=parser.parse_args()
    args.output.mkdir(parents=True,exist_ok=True)
    with args.tasks.open() as f:
        tasks=[(float(r['renal']),float(r['vascular']),float(r['na']),float(r['reab']),
                args.accuracy,r.get('seed_path',''),r.get('seed','initial'),args.blocks,args.amp,args.va,args.sleep)
               for r in csv.DictReader(f)]
    with ProcessPoolExecutor(args.workers, initializer=init_worker, initargs=(args.accuracy,)) as pool:
        from concurrent.futures import as_completed
        futures = [pool.submit(simulate, task) for task in tasks]
        with (args.output/'summary.csv').open('w',newline='') as f:
            writer=csv.DictWriter(f,fieldnames=FIELDNAMES)
            writer.writeheader()
            for future in as_completed(futures):
                row,wave=future.result()
                writer.writerow(row)
                f.flush()
                if wave is not None:
                    name='wave_{renal:g}_{vascular:g}_{na:g}_{reab:g}_{seed}.npz'.format(**row)
                    np.savez_compressed(args.output/name,wave=wave)
                print(tuple(row.get(k) for k in ('renal','vascular','na','reab','status','period','days','dips')),flush=True)

if __name__=='__main__':
    main()
