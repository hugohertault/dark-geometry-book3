# Book 3: a holographic law for the events. Principle ("no bit without a quantum"): in every local Hubble ball of the clock
# congruence (radius R = 3/|theta|), the quanta of geometry are at least as many as the bits of its apparent horizon, A/4.
# Planck units of the CCM construction: vq = 4pi^2/3, v4 = 8pi^2/3.
import math, sympy as sp
ok=lambda c,m: print(('PASS ' if c else 'FAIL ')+m)
th=sp.symbols('theta',positive=True); vq=sp.Rational(4,3)*sp.pi**2; v4=sp.Rational(8,3)*sp.pi**2
R=3/th
Nq=sp.Rational(4,3)*sp.pi*R**3/vq; bits=sp.pi*R**2      # A/4 = 4 pi R^2 / 4
thmax=sp.solve(sp.Eq(Nq,bits),th)[0]
ok(sp.simplify(thmax-3/sp.pi**2)==0,'saturation at theta_max = 3/pi^2 (R* = pi^2 Planck lengths); the principle holds for |theta| <= theta_max')
# today: quanta 10^182 >= bits 10^122 in the Hubble ball: principle satisfied
lP=1.616255e-35; RH=2.99792458e8/(67.7e3/3.0857e22)/lP
print('   today: quanta/bits in the Hubble ball = 10^%.1f (>= 1)'%math.log10((4/3*math.pi*RH**3/float(vq))/(math.pi*RH**2)))
# black hole: clock ball compressed to theta_max holds V_final/vq = A/(theta_max vq) quanta
A=sp.Symbol('A',positive=True)
Ncore=A/(thmax*vq)
ok(sp.simplify(Ncore-A/4)==0,'the compressed clock ball of any black hole then holds exactly A/4 = S_BH quanta')
ok(sp.simplify(thmax*vq-4)==0,'reason: volume/area of a Hubble ball (R/3 = 1/theta) equals volume/area of the core (1/theta_max); theta_max vq = 4')
# events at the limit: density theta/vq per four-volume -> per four-quantum
ev=sp.simplify(thmax*v4/vq); ok(sp.simplify(ev-6/sp.pi**2)==0,'event density at the limit = 6/pi^2 per four-quantum (the zeta(2) of the counting rule is explained)')
# remnant (Ch.10): capacity S_0 quanta >= beta S_0 iff beta <= 1
print('   capacity of the core = S_0 : purifies the radiation only if beta = 1 (Parikh-Wilczek correlations), not thermal beta = 1.48')
# cosmology: mimetic limiting curvature with effective Friedmann H^2 = (8pi/3) rho (1 - rho/rho_m) (Chamseddine-Mukhanov / LQC form)
Hmax=thmax/3; rho_m=sp.simplify(3*Hmax**2*4/(8*sp.pi))   # H_max^2 = (8pi/3)(rho_m/4)
print('   H_max = 1/pi^2 = %.4f ; rho_max = %s = %.3e rho_P (bounce at rho_m) ; LQC (gamma=0.2375): 0.41 rho_P'%(float(Hmax),rho_m,float(rho_m)))
ok(sp.simplify(rho_m-sp.Rational(3,2)/sp.pi**5)==0,'bounce density rho_m = 3/(2 pi^5) rho_P')
# r_min for a solar mass with theta_max = 3/pi^2 (vs 1)
G=6.67430e-11; c=2.99792458e8; Ms=1.98892e30
rs=2*G*Ms/c**2/lP; rmin=(9*rs/(4*float(thmax)**2))**(1/3)*lP
print('   1 Msun: r_min = %.2e m'%rmin)
