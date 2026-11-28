from pathlib import Path
from types import SimpleNamespace
import operator
import re
import numpy as np
import casadi as ca
from scipy.io import loadmat
from scipy.optimize import root

class Vec(list):
    def __call__(self, i):
        return self[i-1]
def translate(name):
    source = Path('published',name+'.m').read_text()
    source = '\n'.join(l.split('%')[0].strip() for l in source.splitlines())
    source = re.sub(r'\.\.\.\s*\n', ' ', source)
    if name=='bp_eqns':
        source = re.sub(r'if +t < tchange\n.*?\nend', 'kappa_AngII=0; kappa_ACEi=0; kappa_ARB=0; kappa_f=0; kappa_f_md=0;',source,flags=re.S)
        source = re.sub(r'if P_ma <= 100\n.*?\nend', 'f(59) = xi_map - max(1,exp(0.0425*(100-P_ma)));',source,flags=re.S)
        source = source.replace('clock_hour = mod(t/60,24);','clock_hour = t/60;')
        begin=source.index('mult_rsna_sleep = 1;')
        end=source.index('N_rsna = N_rsna * mult_rsna;',begin)
        source=source[:begin]+'''mult_rsna, mult_vas, mult_na = sleep_multipliers(clock_hour, mult_rsna_circ, mult_vas_circ, mult_na, circ_vas_amp, circ_vas_phi, sleep_rsna_drop, sleep_vas_drop, sleep_na_relief)
'''+source[end:]
    output=[]
    indent=1
    for line in source.splitlines():
        for line in line.split(';'):
            line=line.strip()
            if not line:
                continue
            if line.startswith('function '):
                ret,head=line[9:].split('=',1)
                head=head.replace(',varargin',',*args') if 'varargin' in head else head
                output += ['def '+head.strip()+':']
                if 'varargin' in line:
                    output += ['    varargin = Vec(args)']
                continue
            if line=='end':
                indent-=1
                if not indent:
                    output += ['    return '+ret.strip()]
                    break
                continue
            line=re.sub(r'\b(varargin)\{([^}]+)\}',r'\1(\2)',line)
            line=re.sub(r'\b(\w+)\(end\s*-\s*(\d+)\)',r'\1(len(\1)-\2)',line)
            line=re.sub(r'^(f|dydt)\(\s*(\d+)\s*\)\s*=',lambda m:f'{m[1]}[{int(m[2])-1}] =',line)
            if '}{' in line or re.search(r'\)\{',line): line='pass'
            line=line.replace('[est,est_RAS]','est,est_RAS').replace('pars(end  )','pars(len(pars))')
            line=re.sub(r'\bor\(', 'mor(',line)
            line=re.sub(r'\band\(', 'mand(',line)
            line=line.replace('&&',' and ').replace('||',' or ').replace('~=','!=')
            line=line.replace('.^','^').replace('./','/').replace('.*','*').replace('^','**')
            line=re.sub(r'~(?!=)\s*','not ',line)
            if line.startswith('for '):
                line='for i in range(1,len(varargin)+1,2):'
            elif line.startswith('if '):
                line += ':'
            elif line.startswith('elseif '):
                indent-=1
                line='elif '+line[7:]+':'
            elif line=='else':
                indent-=1
                line='else:'
            elif ':end' in line:
                line='pass' # unreachable rat-only slices in these two model functions
            output += ['    '*indent+line]
            if line.endswith(':'):
                output += ['    '*(indent+1)+'pass']
                indent+=1
    if output[-1].strip() != 'return '+ret.strip(): output.append('    return '+ret.strip())
    code='\n'.join(output)
    exec(compile(code,name,'exec'),globals())

def zeros(n,m):
    return Vec([0]*n)
def min(a,b):
    return ca.fmin(a,b) if isinstance(a,ca.SX) or isinstance(b,ca.SX) else np.minimum(a,b)
def max(a,b):
    return ca.fmax(a,b) if isinstance(a,ca.SX) or isinstance(b,ca.SX) else np.maximum(a,b)
exp,log,log10,tanh,cos = ca.exp,ca.log,ca.log10,ca.tanh,ca.cos
pi=np.pi
strcmp=operator.eq
true,false=True,False
length=len
logical=bool
mor,mand=lambda a,b:b or a,operator.and_
def get_Cinsulin(t):
    if t<=0 or t>=360:
        return .0226
    if t<90:
        return ((325-22.6)/90*t+22.6)/1000
    return ((22.6-325)/270*(t-360)+22.6)/1000
sleep_grid=np.arange(1000)*.024
distance=abs((sleep_grid-2+12)%24-12)
gate_grid=np.where(distance<=4,.5*(1+np.cos(np.pi*distance/4)),0.)
gate_mean=np.mean(gate_grid)
gate_cos=np.mean(gate_grid*np.cos(2*np.pi*sleep_grid/24))
gate_sin=np.mean(gate_grid*np.sin(2*np.pi*sleep_grid/24))
def sleep_multipliers(t, rsna, vas, na, va, vp, rd, vd, relief):
    d=t-2+12
    d=ca.fabs(d-24*ca.floor(d/24)-12)
    gate=ca.if_else(d<=4,.5*(1+ca.cos(np.pi*d/4)),0)
    def average(amp,phi):
        angle=2*np.pi*phi/24
        return gate_mean+amp*(gate_cos*cos(angle)+gate_sin*ca.sin(angle))
    return (rsna*(1-rd*gate)/(1-rd*average(.10,12)),
            vas*(1-vd*gate)/(1-vd*average(va,vp)),na*(1-relief*gate))
pars=loadmat('pars.mat',simplify_cells=True)
def estrogen(age):
    assert age==40
    return pars['est'],SimpleNamespace(**pars['estRAS'])
for name in ('bp_eqns','kreg_eqns'):
    translate(name)

def make_model():
    x=ca.SX.sym('x',89)
    t=ca.SX.sym('t')
    p=ca.SX.sym('p',7)
    renal,vas,na,reab,amp,va,sleep=[p[k] for k in range(7)]
    bp=Vec(pars['parsBP'])
    k=Vec(np.pad(pars['parsK'],(0,33-len(pars['parsK']))))
    bp[18]=x[85]/x[29]
    for j,i in [(28,52),(32,55),(33,18),(15,7),(6,30),(7,29)]:
        k[j-1]=x[i-1]
    opts=('SS',True,'alt_sim',False,'do_MKX',Vec([0,0]),'do_insulin',Vec([True]),'do_FF',Vec([True]),
          'high K',Vec([0.65*reab,1,0.8*reab]),'TGF_eff',Vec([0,0.55]),'Na intake',na,
          'Circadian RSNA',Vec([1,.10,12,24]),'Circadian Vascular',Vec([1,va,vas,24]),
          'Circadian Renin',Vec([1,.20,6,24]),'Circadian Aldosterone',Vec([1,.20,6,24]),
          'Circadian Tubular Na',Vec([1,amp,renal,24]),
          'Sleep Wake',Vec([1,.10*sleep,.20*sleep,2,4]),
          'Sleep Natriuresis Relief',Vec([1,.25*sleep]))
    # Option branches such as the positive 'Na intake' check remain valid
    # for the nonnegative cases used in this analysis.
    f=bp_eqns(t,Vec(ca.vertsplit(x[:84])),bp,40,0,*opts)
    f+=kreg_eqns(t,Vec(ca.vertsplit(x[84:])),1,k,*opts)
    return ca.Function('rhs',[t,x,p],[ca.vertcat(*f)])

def setup():
    fun=make_model()
    print(fun)

    check=loadmat('equation_check.mat',simplify_cells=True)
    for row,state,ref in zip(check['cases'],check['states'].T,check['F'].T):
        f=np.array(fun(row[0],state,row[1:])).ravel()
        error=abs(f-ref)
        print('Equation parity:',error.max(), 'row',error.argmax()+1)
        assert np.allclose(f,ref,atol=1e-10,rtol=1e-10)

    start=check['x']
    dynamic=np.array([29,35,46,48,50,51,56,62,65,67,68,69,70,71,72,*range(85,90)])-1
    alg=np.setdiff1d(np.arange(89),dynamic)
    order=np.r_[dynamic,alg]
    M=np.eye(89)
    M[45,43]=-0.75
    M[49,33]=-0.2
    S=M[order,:]
    scale=np.maximum(abs(S@start),1e-2)
    change=S/scale[:,None]
    transform=np.linalg.inv(change)
    dyn=ca.SX.sym('dyn',len(dynamic))
    z=ca.SX.sym('z',len(alg))
    t=ca.SX.sym('t')
    p=ca.SX.sym('p',7)
    f=fun(t,transform@ca.vertcat(dyn,z),p)
    dae={'x':dyn,'z':z,'t':t,'p':p,'ode':f[dynamic]/scale[:len(dynamic)],'alg':f[alg]/scale[len(dynamic):]}
    G=ca.Function('G',[z,dyn,p],[ca.substitute(dae['alg'],t,0)])
    J=ca.Function('J',[z,dyn,p],[ca.jacobian(G(z,dyn,p),z)])
    D=1440
    legacy_grid=np.arange(0,7*D+10,10)
    def make_integrator(name,grid,rel,abs_,step):
        return ca.integrator(name,'idas',dae,0,grid.tolist(),
            {'reltol':rel,'abstol':abs_,'max_step_size':step,'max_num_steps':100000,
             'calc_ic':True,'linear_solver':'csparse','suppress_algebraic':False})

    def solve(integrator,state,p):
        v=change@state
        u,z0=np.split(v,[len(dynamic)])
        sol=root(lambda a: np.array(G(a,u,p)).ravel(),z0,
                 jac=lambda a: np.array(J(a,u,p)),tol=1e-10)
        if np.linalg.norm(sol.fun,np.inf)>1e-8:
            raise RuntimeError('Algebraic projection failed')
        out=integrator(x0=u,z0=sol.x,p=p)
        return (transform@np.vstack([np.array(out['xf']),np.array(out['zf'])])).T

    return start, change, len(dynamic), make_integrator, solve
