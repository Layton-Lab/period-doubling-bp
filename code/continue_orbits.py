"""Follow daily or alternating orbits as sleep forcing and calibration change."""
import argparse
import csv
from pathlib import Path
import numpy as np
from scipy.optimize import root
from diagnose_phase import setup

parser=argparse.ArgumentParser(description=__doc__)
parser.add_argument('seed',type=Path)
parser.add_argument('--period',type=int,choices=[1,2],required=True)
parser.add_argument('--renal',type=float,default=4)
parser.add_argument('--na',type=float,default=1.5)
parser.add_argument('--reab',type=float,default=1.034)
parser.add_argument('--output',type=Path,required=True)
parser.add_argument('--nsteps',type=int,default=20)
args=parser.parse_args()
_,T,n,make,solve=setup()
Tinv=np.linalg.inv(T)
day=make('day',np.array([1440]),1e-8,1e-10,20)
path=make('path',np.arange(0,2881,5),1e-8,1e-10,20)
seed=np.load(args.seed)
previous=None

def dip(trace):
    y=trace[:,41]
    w=np.trapezoid(y[72:265],dx=5)/960
    s=(np.trapezoid(y[:73],dx=5)+np.trapezoid(y[264:],dx=5))/480
    return 100*(1-s/w)

with args.output.open('w',newline='') as f:
    w=csv.writer(f);w.writerow(['fraction','period_requested','residual','daily_state_gap','daily_MAP_gap','dip1','dip2'])
    for h in np.linspace(0,1,args.nsteps+1):
        p=[args.renal,14,args.na,args.reab,.08-.02*h,.12+.01*h,h]
        coords=T@seed
        z=coords[n:]
        def P(u):
            return (T@solve(day,Tinv@np.r_[u,z],p)[-1])[:n]
        def Q(u):
            return P(u) if args.period==1 else P(P(u))
        guess=coords[:n]
        if previous is not None:
            guess=2*guess-previous
        try:
            result=root(lambda u:Q(u)-u,guess,options={'xtol':1e-8,'eps':1e-10})
            u=result.x
            err=np.linalg.norm(Q(u)-u,np.inf)
            if err>1e-7:
                print('Unresolved shooting',h,err,flush=True)
                break
            one=np.linalg.norm(P(u)-u,np.inf)
            x=solve(path,Tinv@np.r_[u,z],p)
        except RuntimeError as e:
            print('Solver stopped',h,str(e),flush=True)
            break
        gap=np.max(abs(x[:289,41]-x[288:,41]))
        w.writerow([h,args.period,err,one,gap,dip(x[:289]),dip(x[288:])]);f.flush()
        print(h,err,one,gap,flush=True)
        if args.period==2 and one<1e-5:
            print('Two-day shooting converged to a daily solution',flush=True)
            break
        previous=coords[:n]
        seed=x[0]
