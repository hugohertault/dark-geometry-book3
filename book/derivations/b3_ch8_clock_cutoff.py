# Dark Geometry, Book III, Chapter 8. (c) Hugo Hertault 2026, MIT License.
# The clock as infrared cutoff. rho = 3 n^2 M_P^2 / L^2 with L = phi (clock time, defined up to a shift phi0).
# In the clock framework this is a potential V(phi) = A/(t+phi0)^2 with p = -V, feeding the clock dust: eps' + 3H eps = -Vdot.
# Profile likelihood in phi0 against DESI DR2 BAO + Pantheon+ + CMB priors. Run: python3 -I this.py
import os as _os
HERE=_os.path.dirname(_os.path.abspath(__file__))+'/'
LIK=_os.environ.get('B3_LIKE',HERE+'likelihood')
import sys, json, math, numpy as np
sys.path.insert(0,LIK)
from model import C, OMR
import like
from scipy.integrate import solve_ivp
from scipy.optimize import brentq, minimize
ok=lambda c,m: print(('PASS ' if c else 'FAIL ')+m)
OB=0.02236
lna=np.linspace(np.log(1e-8),0,6000); a=np.exp(lna)
def evolve(A,omc,phi0):
    # units: rho in omega units, H = sqrt(rho)/C [1/Mpc], t in Mpc
    def rhs(x,y):
        t,Rc=y; aa=math.exp(x); V=A/(t+phi0)**2
        rho=OB*aa**-3+OMR*aa**-4+Rc*aa**-3+V; H=math.sqrt(rho)/C
        return [1/H, aa**3*2*V/((t+phi0)*H)]
    H_i=math.sqrt(OMR*a[0]**-4)/C
    s=solve_ivp(rhs,[lna[0],0],[1/(2*H_i),omc],t_eval=lna,method='LSODA',rtol=1e-9,atol=1e-14)
    t,Rc=s.y; V=A/(t+phi0)**2
    rho=OB*a**-3+OMR*a**-4+Rc*a**-3+V
    return np.sqrt(rho)/C, t, Rc, V
def solveA(h,omc,phi0):
    f=lambda lA: evolve(math.exp(lA),omc,phi0)[0][-1]*C-h
    return math.exp(brentq(f,math.log(1e-6*phi0**2*0.3),math.log(10*phi0**2*0.5+1e-300)+5,xtol=1e-12))
def chi2(h,omc,phi0):
    A=solveA(h,omc,phi0); H,t,Rc,V=evolve(A,omc,phi0)
    o=like.observables(lna,H[:,None],OB,Rc[-1]*0+omc+OB)   # CMB prior uses early omega_m (Rc frozen before z~10)
    return float(o['cmb'][0]+o['bao'][0]+o['sn'][0]),A,H,t,Rc,V
# sanity: phi0 huge -> LCDM (1422.03)
c_l=chi2(0.6831,0.1197,1e9)[0]
ok(abs(c_l-1422.03)<0.1,'phi0 -> infinity reproduces LCDM: chi2=%.2f'%c_l)
res=[]
for lphi in [3.5,3.75,4.0,4.25,4.5,5.0,6.0]:
    phi0=10**lphi
    r=minimize(lambda p: chi2(p[0],p[1],phi0)[0] if 0.6<p[0]<0.8 and 0.08<p[1]<0.16 else 1e9,[0.68,0.12],method='Nelder-Mead',options=dict(xatol=1e-5,fatol=1e-3))
    X,A,H,t,Rc,V=chi2(r.x[0],r.x[1],phi0)
    t0=t[-1]; n=math.sqrt(A/3)  # V = 3 n^2 M^2/L^2 -> in these units 3 M^2 H^2 = rho C^2 H^2... n^2 = A/(3 C^2)
    n=math.sqrt(A)/(math.sqrt(3)*C)
    # effective w of the "dark energy" in an LCDM split: rho_DE,eff = rho_tot - (omc_early a^-3 + ...)
    i=np.argmin(abs(a-0.1)); omc_eff=Rc[i]
    rde=V+(Rc-omc_eff)*a**-3
    wde=-1-np.gradient(np.log(rde),lna)/3
    res.append(dict(log10_phi0_Mpc=lphi,chi2=X,dchi2=X-1422.03,h=r.x[0],omc=r.x[1],n=n,phi0_over_t0=phi0/t0,w0_eff=float(wde[-1]),dust_gain=float(Rc[-1]/Rc[0]-1)))
    print('   phi0=10^%.2f Mpc (phi0/t0=%.2f)  chi2=%.2f (d=%+.2f)  n=%.3f  w_eff(0)=%.3f  dust gained since early times=%.1f%%'%(lphi,phi0/t0,X,X-1422.03,n,wde[-1],100*(Rc[-1]/Rc[0]-1)))
best=min(res,key=lambda d:d['chi2'])
ok(best['dchi2']>-4,'the clock cutoff V=3n^2M^2/(t+phi0)^2 gives no significant improvement over LCDM (best d chi2=%+.2f)'%best['dchi2'])
ok(all(r['w0_eff']>-1 for r in res),'it is quintessence-like (w_eff>-1): it cannot produce the phantom crossing preferred by DESI')
json.dump(res,open(HERE+'b3_ch8_clock_cutoff.json','w'),indent=1)
