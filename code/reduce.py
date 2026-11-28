"""Evaluate Schur-complement reductions of the daily return map."""
from pathlib import Path
import numpy as np
import pandas as pd

base=Path(__file__).resolve().parents[1]
rows=[]
for path in sorted((base/'data').glob('*_h*_tol*.npz')):
    d=np.load(path)
    J=d['J']
    label, hour, tol=path.stem.rsplit('_',2)
    for name,ind in [('water',[0]),('sodium',[5]),('water+sodium',[0,5])]:
        rem=np.setdiff1d(np.arange(J.shape[0]),ind)
        A=J[np.ix_(ind,ind)]
        B=J[np.ix_(ind,rem)]
        C=J[np.ix_(rem,ind)]
        D=J[np.ix_(rem,rem)]
        E=A+B@np.linalg.solve(-np.eye(len(rem))-D,C)
        raw=np.min(np.linalg.eigvals(A).real)
        effective=np.min(np.linalg.eigvals(E).real)
        rows.append([label,int(hour[1:]),int(tol[3:]),name,float(d['eigenvalue']),
                     raw,effective,np.linalg.det(np.eye(len(ind))+E),
                     max(abs(np.linalg.eigvals(D))),
                     np.linalg.cond(np.eye(len(rem))+D),float(d['residual'])])
table=pd.DataFrame(rows,columns=['case','clock_hour','tol_exponent','retained','full_multiplier',
    'direct_multiplier','effective_at_minus_one','flip_determinant','complement_radius','complement_condition','shooting_residual'])
table.to_csv(base/'data'/'reduction.csv',index=False)
