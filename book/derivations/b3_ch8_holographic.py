# Dark Geometry, Book III, Chapter 8. (c) Hugo Hertault 2026, MIT License.
# Holographic bounds, holographic dark energy (Li 2004) against DESI DR2 + Pantheon+ + CMB priors,
# and its reading as a dark clock (restricted monotonicity bound of Book I).
# Needs likelihood/{like.py,model.py} and data/ (run fetch_data.sh) (see ch4 trace diffusion script). Run: python3 -I this.py
import os as _os
HERE=_os.path.dirname(_os.path.abspath(__file__))+'/'
LIK=_os.environ.get('B3_LIKE',HERE+'likelihood')
import sys, json, math, numpy as np
sys.path.insert(0,LIK)
from model import C, OMR
import like
from scipy.optimize import minimize
from scipy.integrate import solve_ivp
ok=lambda c,m: print(('PASS ' if c else 'FAIL ')+m)
OB=0.02236
lna=np.linspace(np.log(1e-8),0,6000)
# --- 0. CKN numbers
hbar=1.054571817e-34; c=2.99792458e8; G=6.67430e-11; eV=1.602176634e-19; Mpc=3.0857e22
H0=67.7e3/Mpc; rhoc=3*H0**2/(8*math.pi*G)*c**2   # J/m^3
E4=lambda rho:(rho*(hbar*c)**3)**0.25/eV*1e3       # meV
print('   rho_crit^(1/4) = %.2f meV ; rho_Lambda^(1/4) = %.2f meV'%(E4(rhoc),E4(0.69*rhoc)))
# CKN saturation with L = Hubble radius is the Friedmann equation: rho_max = 3 c^2/(8 pi G L^2) * (c^2) = rho_crit
ok(abs(3*c**2/(8*math.pi*G*(c/H0)**2)*c**2/rhoc-1)<1e-12,'CKN bound with L = c/H is the critical density (Friedmann): no prediction without a choice of L')
# --- 1. Li HDE: rho_DE = 3 cH^2 M^2 / R_E^2 ; w_DE = -1/3 - 2 sqrt(Om_DE)/(3 cH)
def H_hde(h,omc,cH):
    om=(omc+OB)/h**2; orr=OMR/h**2; od0=1-om-orr
    def rhs(x,y):
        lnH,lnOd=y; Od=math.exp(lnOd); a=math.exp(x)
        Or=orr*a**-4*math.exp(-2*lnH)
        wde=-1/3-2*math.sqrt(Od)/(3*cH); wt=Or/3+wde*Od
        return [-1.5*(1+wt), -3*(1+wde)+3*(1+wt)]
    s=solve_ivp(rhs,[0,lna[0]],[0,math.log(od0)],t_eval=lna[::-1],rtol=1e-8,atol=1e-10)
    lnH=s.y[0][::-1]; Od=np.exp(s.y[1][::-1])
    return h*np.exp(lnH)/C*100/100, Od   # H in 1/Mpc: h*100 km/s/Mpc / c ; C = c in km/s /100? check below
# calibrate unit: like.H_w0wa returns sqrt(..)/C with omegas (h^2 units), so H0 = h/C
def Hcurve(h,omc,cH):
    om=(omc+OB); orr=OMR
    def rhs(x,y):
        lnE,lnOd=y; Od=math.exp(lnOd); a=math.exp(x)
        Or=orr/h**2*a**-4*math.exp(-2*lnE)
        wde=-1/3-2*math.sqrt(max(Od,1e-30))/(3*cH); wt=Or/3+wde*Od
        return [-1.5*(1+wt), -3*(1+wde)+3*(1+wt)]
    od0=1-(om+orr)/h**2
    s=solve_ivp(rhs,[0,lna[0]],[0,math.log(od0)],t_eval=lna[::-1],method='LSODA',rtol=1e-9,atol=1e-12)
    E=np.exp(s.y[0][::-1]); Od=np.exp(s.y[1][::-1])
    return h*E/C, Od
def chi2_hde(p):
    h,omc,cH=p
    if not(0.5<h<0.9 and 0.05<omc<0.2 and 0.2<cH<3): return 1e9
    H,_=Hcurve(h,omc,cH); o=like.observables(lna,H[:,None],OB,omc+OB)
    return float(o['cmb'][0]+o['bao'][0]+o['sn'][0])
def chi2_lcdm(p):
    h,omc=p; H=like.H_w0wa(lna,h,omc,OB)
    o=like.observables(lna,H[:,None],OB,omc+OB); return float(o['cmb'][0]+o['bao'][0]+o['sn'][0])
# sanity: HDE with large cH -> w -> -1/3 is NOT LCDM; check integrator by LCDM-like test: compare E(z) for cH big vs analytic w=-1/3? skip; check today E=1
Ht,Odt=Hcurve(0.68,0.12,0.8); ok(abs(Ht[-1]*C/0.68-1)<1e-9,'HDE integrator normalised (E(0)=1)')
rl=minimize(chi2_lcdm,[0.68,0.119],method='Nelder-Mead',options=dict(xatol=1e-6,fatol=1e-4))
print('   LCDM chi2 = %.2f at h=%.4f omc=%.4f'%(rl.fun,*rl.x))
best=None
for c0 in (0.6,0.8,1.0):
    r=minimize(chi2_hde,[0.67,0.12,c0],method='Nelder-Mead',options=dict(xatol=1e-6,fatol=1e-4,maxiter=4000))
    if best is None or r.fun<best.fun: best=r
h,omc,cH=best.x
print('   HDE  chi2 = %.2f at h=%.4f omc=%.4f c=%.4f ; Delta chi2 vs LCDM = %+.2f (one extra parameter)'%(best.fun,h,omc,cH,best.fun-rl.fun))
H,Od=Hcurve(h,omc,cH); a=np.exp(lna)
wde=-1/3-2*np.sqrt(Od)/(3*cH)
for z in (0,0.5,1,2):
    i=np.argmin(abs(lna+math.log1p(z))); print('   z=%.1f  Om_DE=%.3f  w_DE=%.3f'%(z,Od[i],wde[i]))
ok(wde[-1]<-1,'best-fit HDE crosses into the phantom regime today (c<1): w_DE(0)=%.3f'%wde[-1])
# --- 2. clock reading: V = -w rho_DE, eps = rho_c + (1+w) rho_DE (as Ch.2); restricted monotonicity bound
E2=(H*C/h)**2
rde=Od*E2                         # units rho_crit0 (h-free)
oc=omc/h**2; ob=OB/h**2; orr=OMR/h**2
V=-wde*rde; eps=oc*a**-3+(1+wde)*rde
rho=E2; p=wde*rde+orr*a**-4/3; wt=p/rho
dV=np.gradient(V,lna)            # dV/dlna = Vdot/H
bound=-(wt*eps+4*(1+wt)*V)
m=a>0.2
viol=m&(dV<bound)
zz=1/a-1
print('   min eps/rho_c over z<4: %.3f'%(eps[m]/(oc*a[m]**-3)).min())
ok((eps[m]>0).all(),'clock dust stays positive for z<4')
if viol.any(): print('   restricted monotonicity bound violated for z in (%.2f, %.2f)'%(zz[viol].min(),zz[viol].max()))
else: print('   restricted monotonicity bound respected for z<4')
ok(not viol.any(),'HDE read as a clock respects the restricted monotonicity bound (Book I) for z<4')
# phantom: (1+w)<0 means eps < CDM today: dust deficit
print('   dust today / CDM = %.3f ; V(0)/rho_DE0 = %.3f'%(eps[-1]/oc,V[-1]/rde[-1]))
# --- 3. Hubble-scale cutoff (Hsu 2004): rho_DE = 3c^2 M^2 H^2 -> Om_DE constant; with exchange (clock): Om_DE = c^2 at all times
print('   Hubble cutoff: Om_DE = const = 0.69 at all z  ->  BBN/CMB need Om_DE(z=1100) < ~0.02: excluded with or without exchange')
json.dump(dict(lcdm=dict(chi2=rl.fun,h=rl.x[0],omc=rl.x[1]),hde=dict(chi2=best.fun,h=h,omc=omc,c=cH,w0=float(wde[-1])),
  second_law_violated=bool(viol.any())),open(HERE+'b3_ch8_holographic.json','w'),indent=1)
