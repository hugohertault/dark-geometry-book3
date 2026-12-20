# Dark Geometry, Book III, Chapter 2. (c) Hugo Hertault 2026, MIT License.
# Unimodular gravity, nonconservative unimodular gravity (Josset-Perez-Sudarsky) and the dark clock.
import sympy as sp, numpy as np, math
from scipy.integrate import quad
ok=lambda c,m: print(('PASS ' if c else 'FAIL ')+m)

# 1. Mimetic clock with potential in FRW: T = eps u u - V g. Conservation <=> eps' + 3H eps = -V'
t=sp.symbols('t'); a=sp.Function('a')(t); eps=sp.Function('eps')(t); V=sp.Function('V')(t)
H=sp.diff(a,t)/a
rho=eps+V; p=-V
cons=sp.diff(rho,t)+3*H*(rho+p)
ok(sp.simplify(cons-(sp.diff(eps,t)+3*H*eps+sp.diff(V,t)))==0,'clock: d(eps+V)/dt+3H eps = 0  <=>  eps_dot+3H eps = -V_dot')
# JPS: G + (Lambda0 + kappa Q) g = kappa T_m, div T_m = J = grad Q.  Identify T_m = eps u u, Q = V:
# then Friedmann H^2 = kappa/3 (eps) + (Lambda0 + kappa V)/3 identical to the clock's H^2 = kappa/3 (eps+V) + Lambda0/3.
k,L0=sp.symbols('kappa Lambda0',positive=True)
ok(sp.simplify(k/3*eps+(L0+k*V)/3-(k/3*(eps+V)+L0/3))==0,'Friedmann of JPS with Q=V equals Friedmann of the clock')
# u^a J_a: with u_a = -d_a phi and V=V(phi): J_a = V'(phi) d_a phi = -V' u_a  -> purely along u (no momentum exchange)
phi=sp.symbols('phi'); Vf=sp.Function('Vf')
x0,x1=sp.symbols('x0 x1'); ph=sp.Function('ph')(x0,x1)
J=[sp.diff(Vf(ph),x0),sp.diff(Vf(ph),x1)]; dph=[sp.diff(ph,x0),sp.diff(ph,x1)]
# transverse component J + (J.u)u with u ~ dph, |dph|^2 = -1 (2D Minkowski diag(-1,1))
eta=sp.diag(-1,1); Jdotu=sum(eta[i,i]*J[i]*dph[i] for i in range(2))
cross=sp.simplify(J[0]*dph[1]-J[1]*dph[0])
ok(cross==0,'J = grad V(phi) is parallel to grad phi: no transverse force, the dust stays geodesic (dJ=0 automatic)')

# 2. CPL fit (DESI DR2 BAO + Pantheon+ + CMB priors) read as a clock: dark sector = eps + V with p = -V
#    V = -w rho_DE ; eps = rho_c + (1+w) rho_DE ;  J0 = dV/dt (energy fed into Lambda_eff = kappa V)
w0,wa=-0.849,-0.56; Om=0.3121; Ob=0.0487; Oc=Om-Ob; Ode=1-Om
w=lambda aa: w0+wa*(1-aa)
def rde(aa):
    I,_=quad(lambda x: 3*(1+w(x))/x,aa,1.0); return Ode*math.exp(I)
Vf_=lambda aa: -w(aa)*rde(aa)
epsf=lambda aa: Oc*aa**-3+(1+w(aa))*rde(aa)
for z in (0,0.5,1,2,3):
    aa=1/(1+z); print('   z=%.1f  V/rho_c0=%.4f  eps/rho_c,LCDM=%.4f  w=%.3f'%(z,Vf_(aa),epsf(aa)/(Oc*aa**-3),w(aa)))
# where does V peak / when does it rise?
aas=np.linspace(0.2,1,2001); Vs=np.array([Vf_(x) for x in aas])
imax=np.argmax(Vs)
from scipy.optimize import minimize_scalar
amax=minimize_scalar(lambda x: -Vf_(x),bounds=(aas[imax-1],aas[imax+1]),method='bounded',options={'xatol':1e-10}).x; zmax=1/amax-1
i3=np.argmin(abs(aas-0.25))
print('   V maximal at z=%.3f : V_max=%.4f ; V(z=3)=%.4f ; V(0)=%.4f (units rho_crit0)'%(zmax,Vs[imax],Vs[i3],Vs[-1]))
ok(0.3<zmax<1.5,'CPL history read as a clock: Lambda_eff = kappa V rises until z~%.1f, then falls'%zmax)
print('   rise z=3 -> z_max: %.1f%% of rho_DE0 rise in potential density ; fall z_max -> 0: %.1f%% of rho_DE0 fall in potential density'%(100*(Vs[imax]-Vs[i3])/Ode,100*(Vs[imax]-Vs[-1])/Ode))
print('   dust today / LCDM CDM = %.2f ; dust at z=1 / LCDM = %.3f'%(epsf(1.0)/Oc,epsf(0.5)/(Oc*8)))
# dust goes negative?  (1+w)<0 at high z -> eps below CDM: check positivity
ok(min(epsf(x) for x in aas)>0,'clock dust density stays positive over 0<z<4')
# 3. Restricted monotonicity bound (Book I): Vdot >= -H[w_tot eps + 4(1+w_tot) V]; rising V always OK when w_tot>=0? check at all a
def wtot(aa):
    rho=Om*aa**-3+rde(aa)+9.1e-5*aa**-4; p=w(aa)*rde(aa)+9.1e-5*aa**-4/3; return p/rho
viol=[]
for i in range(1,len(aas)-1):
    aa=aas[i]; dVda=(Vs[i+1]-Vs[i-1])/(aas[i+1]-aas[i-1]); Vdot_over_H=aa*dVda
    bound=-(wtot(aa)*epsf(aa)+4*(1+wtot(aa))*Vs[i])
    if Vdot_over_H<bound: viol.append(1/aa-1)
ok(not viol,'restricted bound at all interior grid points')
print('   restricted monotonicity bound violated for z in',(round(min(viol),2),round(max(viol),2)) if viol else 'nowhere')
# 4. Landau-Benetti-Perez-Sudarsky let both baryons and dark matter diffuse (fraction alpha); clock: only the dust
print('   clock reading fixes alpha_baryon = 0 (baryons are not the clock dust)')
# 5. Henneaux-Teitelboim uncertainty for today: reference scale hbar c / V4 (past light cone 4-volume)
hbar=1.054571817e-34; c=2.99792458e8; G=6.67430e-11; lp=math.sqrt(hbar*G/c**3)
Lam=1.1e-52; V4=(0.744/ (Lam*lp**2))**2*lp**4   # Lambda0 sqrt(V0) = 0.744 in Planck units (continuum-lambda/RAPPORT.md)
rhoL=Lam*c**4/(8*math.pi*G)
print('   V4 = %.2e m^4 ; hbar c/V4 = %.1e J/m^3 = 10^%.0f rho_Lambda'%(V4,hbar*c/V4,math.log10(hbar*c/V4/rhoL)))
ok(hbar*c/V4/rhoL<1e-100,'HT reference scale hbar c/V4 only, no predicted variance')
