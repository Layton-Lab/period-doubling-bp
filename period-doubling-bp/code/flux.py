"""Resolve the daily sodium and water balances along each critical mode."""
import argparse
from pathlib import Path
import numpy as np
from diagnose_phase import setup

p=argparse.ArgumentParser(description=__doc__)
p.add_argument('file',type=Path)
args=p.parse_args()
source=np.load(args.file)
_, T,n,make,solve=setup()
initial=source['trajectory'][0]
mode=source['mode']
q=np.linalg.solve(T,np.r_[mode,np.zeros(89-n)])
t=np.arange(0,1440.01,.1)
trajectory=make('flux',t,1e-10,1e-12,10)
h=2e-6
dx=(solve(trajectory,initial+h*q,source['p'])-
    solve(trajectory,initial-h*q,source['p']))/(2*h)
storage=dx[:,[28,50]]
loss=dx[:,[82,26]]-dx[:,[83,27]]
direct=np.trapezoid(loss,t,axis=0)
balance=storage[0]-storage[-1]
expected=(1-float(source['eigenvalue']))*storage[0]
print('flux / storage change / predicted',direct,balance,expected,flush=True)
np.savetxt(args.file.with_name(args.file.stem+'_flux.csv'),
           np.c_[t,storage,loss],delimiter=',',comments='',
           header='Minute,VolumeMode,SodiumMode,WaterNetLossMode,SodiumNetLossMode')
