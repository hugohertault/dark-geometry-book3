# Dark Geometry, Book III, Chapter 4. (c) Hugo Hertault 2026, MIT License.
# Can the trace identity supply the late time scale that a Sorkin-type Lambda lacks?
# Model: the clock dust feeds Lambda_eff (Ch.2: nonconservative unimodular = clock with potential),
#   d rho_c/dlna = -3 rho_c - xi f rho_c/H ,  d rho_L/dlna = + xi f rho_c/H ,
#   f = 1 - 3 w_tot (trace fraction; I = f/10 in the trace identity), or f = 1 from a start a_i (Ch.4 model 3).
# Lambda_0 = 0: ALL of Lambda is fed by the dust (the predictive version), or Lambda_0 free.
# Data: DESI DR2 BAO + Pantheon+ (z>0.01) + Planck 2018 distance priors, likelihood of mode-conforme/test-sorkin-desi.
# Needs likelihood/{like.py,model.py} and data/ (run fetch_data.sh). Run: python3 -I this.py
import os as _os
HERE=_os.path.dirname(_os.path.abspath(__file__))+'/'
LIK=_os.environ.get('B3_LIKE',HERE+'likelihood')
import sys, json, numpy as np
sys.path.insert(0,LIK)
from model import C, OMR
import like
from scipy.optimize import minimize
OB=0.02236
lna=np.linspace(np.log(1e-8),0,6000); d=lna[1]-lna[0]; a=np.exp(lna)

def _rhs(i_a,Rc,rL,x,weight,ai):
    aa=i_a; rc=Rc*aa**-3; rb=OB*aa**-3; rr=OMR*aa**-4
    rho=rc+rb+rr+rL; wt=(rr/3-rL)/rho
    f=(1-3*wt) if weight=='trace' else (1.0 if (ai is None or aa>=ai) else 0.0)
    sF=x*f*rc/np.sqrt(rho)               # xi f rho_c / H  (omega units), xi = x * 100 km/s/Mpc
    return -sF*aa**3, sF, rho, sF
def history(omc,x,L0=0.0,weight='trace',ai=None,return_w=False):
    """comoving dust Rc = rho_c a^3 (exact redshift), RK2 midpoint in ln a"""
    Rc=omc; rL=L0; Hs=np.empty_like(a); ws=np.empty_like(a)
    for i in range(len(a)):
        dR,dL,rho,sF=_rhs(a[i],Rc,rL,x,weight,ai); Hs[i]=np.sqrt(rho)
        ws[i]=-1-sF/(3*rL) if rL>0 else np.nan
        if i<len(a)-1:
            am=np.exp(lna[i]+d/2); dR2,dL2,_,_=_rhs(am,Rc+dR*d/2,rL+dL*d/2,x,weight,ai)
            Rc+=dR2*d; rL+=dL2*d
    if return_w: return Hs/C,Rc,rL,ws
    return Hs/C, Rc, rL
def chi2(omc,x,**kw):
    H,rc,rL=history(omc,x,**kw)
    if not np.all(np.isfinite(H)) or rL<0 or rc<0: return 1e9,None
    o=like.observables(lna,H[:,None],OB,omc+OB)
    tot=float(o['cmb'][0]+o['bao'][0]+o['sn'][0])
    return tot,dict(h=float(o['h'][0]),OmL=float(rL/(o['h'][0])**2),omc0=float(rc))
ok=lambda c,m: print(('PASS ' if c else 'FAIL ')+m)
out={}
# 0. LCDM reference with this integrator (x=0, L0 free)
def lc(p):
    H=np.sqrt(((p[1])*a**-3+OB*a**-3+OMR*a**-4+p[0]))/C
    o=like.observables(lna,H[:,None],OB,p[1]+OB); return float(o['cmb'][0]+o['bao'][0]+o['sn'][0])
r=minimize(lc,[0.32,0.12],method='Nelder-Mead',options=dict(xatol=1e-6,fatol=1e-4,maxiter=4000))
assert r.success
out['lcdm']=dict(chi2=r.fun,omL=r.x[0],omc=r.x[1]); print('LCDM chi2 = %.2f (reference 1422.03)'%r.fun)
# 1. Trace-weighted feeding, Lambda_0 = 0 (predictive)
best=None
for lx0 in (-6.5,-6.2,-5.9):
    r=minimize(lambda p: chi2(p[0],10**p[1])[0],[0.12,lx0],method='Nelder-Mead',options=dict(xatol=1e-6,fatol=1e-3,maxiter=3000))
    if best is None or r.fun<best.fun: best=r
assert best.success
best.x=np.array([best.x[0],10**best.x[1]])
c,info=chi2(*best.x); out['trace_L0zero']=dict(chi2=c,dchi2=c-out['lcdm']['chi2'],omc=best.x[0],x=best.x[1],**info)
print('trace-weighted, Lambda0=0 : chi2=%.2f  dchi2=%+.1f  x=%.4e (xi/H0=%.3e) h=%.4f'%(c,c-out['lcdm']['chi2'],best.x[1],best.x[1]/info['h'],info['h']))
# effective dark-energy equation of state of the fed Lambda: w_L = -1 - (d ln rho_L/d ln a)/3
def wL(omc,x,L0=0.0): return history(omc,x,L0,return_w=True)[3]
w=wL(*best.x)
for z in (0,0.5,1,2):
    i=np.argmin(abs(lna+np.log1p(z))); print('   w_Lambda(z=%g) = %.3f'%(z,w[i]))
out['trace_L0zero']['w']={str(z):float(w[np.argmin(abs(lna+np.log1p(z)))]) for z in (0,0.5,1,2)}
# log dependence on the start of the integration: rho_L per e-fold in the radiation era
src=best.x[1]*(best.x[0]+OB)*best.x[0]/OMR**1.5
print('   radiation era: rho_L gained per e-fold = %.3e (omega units), i.e. Lambda grows like ln a: start dependence logarithmic'%src)
out['trace_L0zero']['per_efold_rad']=src
# 2. Trace-weighted feeding with Lambda_0 free
r=minimize(lambda p: chi2(p[0],abs(p[1])*1e-6,L0=p[2])[0] if p[2]>=0 else 1e9,[0.12,0.1,0.3],method='Nelder-Mead',options=dict(xatol=1e-7,fatol=1e-3,maxiter=4000))
assert r.success
r.x=np.array([r.x[0],abs(r.x[1])*1e-6,r.x[2]])
c,info=chi2(r.x[0],r.x[1],L0=r.x[2]); out['trace_L0free']=dict(chi2=c,dchi2=c-out['lcdm']['chi2'],omc=r.x[0],x=r.x[1],L0=r.x[2],**info)
print('trace-weighted, Lambda0 free: chi2=%.2f dchi2=%+.1f x=%.4e (xi/H0=%.3e), fed fraction of Lambda = %.2f'%(c,c-out['lcdm']['chi2'],r.x[1],r.x[1]/info['h'],1-r.x[2]/(info['OmL']*info['h']**2)))
# 3. start-epoch dependence: trace-weighted vs constant rate (model 3) with Lambda0=0, Omega_L fixed at fit value
def needed_x(weight,ai=None):
    from scipy.optimize import brentq
    tgt=out['trace_L0zero']['OmL']*out['trace_L0zero']['h']**2
    g=lambda x: history(out['trace_L0zero']['omc'],x,weight=weight,ai=ai)[2]-tgt
    return brentq(g,1e-9,50)
for ai in (1e-6,1e-4,1e-3):
    xc=needed_x('const',ai); print('   constant rate from a_i=%g : x needed = %.3e'%(ai,xc))
    out.setdefault('const_ai',{})[str(ai)]=xc
ok(abs(out['lcdm']['chi2']-1422.0256)<0.01,'distance likelihood matches the reference')
ok(abs(out['trace_L0zero']['dchi2'])<0.01 and abs(out['trace_L0free']['dchi2'])<0.01,'trace-weighted comparisons have |delta chi2| < .01')
ok(src>0 and all(abs(v+1)<2e-6 for v in out['trace_L0zero']['w'].values()),'early source and four low-redshift samples')
json.dump(out,open(HERE+'b3_ch4_trace_diffusion.json','w'),indent=1)
