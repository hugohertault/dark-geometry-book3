# Dark Geometry, Book III, Chapter 9. (c) Hugo Hertault 2026, MIT License.
# The dark clock inside a Schwarzschild black hole.
import sympy as sp, math, numpy as np
from scipy.integrate import quad
ok=lambda c,m: print(('PASS ' if c else 'FAIL ')+m)
# 1. Painleve-Gullstrand time solves the clock constraint g^{mn} dT dT = -1 on Schwarzschild (G=c=1, rs=2M)
t,r,rs=sp.symbols('t r r_s',positive=True)
f=1-rs/r
# T = t + int sqrt(rs/r)/f dr  -> dT/dt = 1, dT/dr = sqrt(rs/r)/f
dTt=1; dTr=sp.sqrt(rs/r)/f
norm=sp.simplify(-dTt**2/f + f*dTr**2)
ok(sp.simplify(norm+1)==0,'Painleve-Gullstrand time T satisfies g^{mn} dT dT = -1: the clock in Schwarzschild is PG time (C=0, no dust energy)')
# 2. expansion of the congruence and volume element of a dust shell (Lemaitre): dV ~ r^{3/2}
R,T=sp.symbols('R T',real=True)
rL=(sp.Rational(3,2)*(R-T))**sp.Rational(2,3)*rs**sp.Rational(1,3)
gRR=rs/rL
dV=rL**2*sp.sqrt(gRR)
theta=sp.simplify(sp.diff(sp.log(dV),T))
ok(sp.simplify(theta.subs(R,T+sp.Symbol('x',positive=True)) - (-sp.Rational(3,2)*sp.sqrt(rs/rL**3)).subs(R,T+sp.Symbol('x',positive=True)))==0,'expansion theta = -(3/2) sqrt(rs/r^3)')
ok(sp.simplify(sp.diff(rL,R)*sp.sqrt(rL/rs)-1)==0,'on a clock slice the spatial volume is flat: dV = 4 pi r^2 dr')
# 3. proper time horizon -> r=0 along the clock: tau = (2/3) rs/c
c=2.99792458e8; G=6.67430e-11; Ms=1.98892e30; lP=1.616255e-35
for name,M in (('10 Msun',10*Ms),('Sgr A* (4.3e6)',4.3e6*Ms),('M87* (6.5e9)',6.5e9*Ms)):
    rS=2*G*M/c**2; tau=2/3*rS/c
    print('   %-16s r_s=%.3e m  tau(horizon->r=0)=%.3e s = %.3g h'%(name,rS,tau,tau/3600))
# 4. interior volume: clock slice (4pi/3) rs^3, constant; Christodoulou-Rovelli maximal volume ~ 3 sqrt3 pi M^2 v
rS=2*G*4.3e6*Ms/c**2; v=c*1e10*3.156e7
Vclock=4*math.pi/3*rS**3; VCR=3*math.sqrt(3)*math.pi*(rS/2)**2*v
print('   Sgr A*: V_CR(10 Gyr)/V_clock = %.1e'%(VCR/Vclock))
ok(abs(VCR/Vclock-(9*math.sqrt(3)/16)*v/rS)/(VCR/Vclock)<1e-12,'ratio = (9 sqrt3/16) c t / r_s')
# 5. limiting curvature |theta|<=theta_max: each shell stops at r_min = (9 rs/(4 theta_max^2))^(1/3);
#    the clock ball inside the horizon (flat volume 4pi rs^3/3) is compressed to shell sum = int 4pi r^2 dr (r_min/r)^{3/2} = A/theta_max
for rsv,thm in ((1.0,1e3),(2.0,57.0),(3e3,1/1.6e-35)):
    rmin=(9*rsv/(4*thm**2))**(1/3)
    q=rmin/rsv; Vf=rsv**3*(quad(lambda u:4*math.pi*u**2,0,q)[0]+q**1.5*quad(lambda u:4*math.pi*u**0.5,q,1,epsrel=1e-12)[0])   # shells already inside r_min keep their volume
    ok(abs(Vf/(4*math.pi*rsv**2/thm*(1-q**1.5/2))-1)<1e-6,'shell sum = (A/theta_max)[1-(r_min/r_s)^{3/2}/2] -> A/theta_max (r_s=%g, theta_max=%g)'%(rsv,thm))
for name,M in (('1 Msun',Ms),('Sgr A*',4.3e6*Ms)):
    rS=2*G*M/c**2; rmin=(9*rS*lP**2/4)**(1/3); A=4*math.pi*rS**2
    print('   %-8s theta_max=1/l_P: r_min=%.2e m ; leading V_stop/l_P^3 ~ A/l_P^2 = 10^%.2f = 4 S_BH'%(name,rmin,math.log10(A/lP**2)))
# 6. accretion of clock dust (Babichev et al. 2004: Mdot = 4 pi A M^2 (rho+p), A=4 for dust-like): only eps accretes, V (p=-V) does not
for rho,lab in ((0.26*3*(67.7e3/3.0857e22)**2/(8*math.pi*G),'cosmic mean'),(0.4e9*1.602e-19/c**2*1e6,'solar neighbourhood 0.4 GeV/cm3')):
    tg=c**3/(16*math.pi*G**2*10*Ms*rho)/3.156e7
    print('   illustrative growth time of a 10 Msun BH by clock dust (%s): %.1e yr'%(lab,tg))
