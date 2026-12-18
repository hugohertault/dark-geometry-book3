# Dark Geometry, Book III, Chapter 9. (c) Hugo Hertault 2026, MIT License.
# A holographic condition on the events ("no bit without a quantum"): in every local Hubble ball of the clock congruence
# (radius R = 3/|theta|), the units of volume are at least as many as the bits assigned to its boundary, A/4.
# Planck units, ell = ell_P; v4 = 8pi^2/3; both normalisations of the unit of three-volume.
import math, sympy as sp
ok=lambda c,m: print(('PASS ' if c else 'FAIL ')+m)
th,vq,A=sp.symbols('theta v_q A',positive=True); v4=sp.Rational(8,3)*sp.pi**2
R=3/th
Nq=sp.Rational(4,3)*sp.pi*R**3/vq; bits=sp.pi*R**2      # A/4 = 4 pi R^2 / 4
thmax=sp.solve(sp.Eq(Nq,bits),th)[0]
ok(sp.simplify(thmax-4/vq)==0,'saturation at theta_max = 4/v_q, R* = 3 v_q/4; the condition holds for |theta| <= theta_max')
Ncore=A/(thmax*vq)
ok(sp.simplify(Ncore-A/4)==0,'the compressed clock ball of a Schwarzschild black hole then holds exactly A/4 units, for every v_q')
ok(sp.simplify(thmax*vq-4)==0,'reason: volume/area of a Hubble ball (R/3 = 1/theta) equals volume/area of the core (1/theta_max)')
lP=1.616255e-35; RH=2.99792458e8/(67.7e3/3.0857e22)/lP
G=6.67430e-11; c=2.99792458e8; Ms=1.98892e30; rs=2*G*Ms/c**2/lP
vals={}
for label,v in (('4 pi^2/3',sp.Rational(4,3)*sp.pi**2),('2 pi^2',2*sp.pi**2)):
    t=thmax.subs(vq,v); ev=sp.simplify(t*v4/v); Hmax=t/3; rho_m=sp.simplify(3*Hmax**2*4/(8*sp.pi))   # H_max^2 = (8pi/3)(rho_m/4)
    vals[label]=(t,ev,rho_m)
    print('   v_q = %-9s theta_max = %s = %.4f ; R* = %.3f l_P ; events at the limit: %s = %.4f per unit of four-volume'%(label,t,float(t),float(3/t),ev,float(ev)))
    print('   %-15s H_max = %.4f ; bounce density rho_m = %s = %.3e rho_P (loop quantum cosmology: 0.41 rho_P, ratio %.0f)'%('',float(Hmax),rho_m,float(rho_m),0.41/float(rho_m)))
    print('   %-15s today: units/bits in the Hubble ball = 10^%.1f ; 1 Msun: r_min = %.2e m'%('',math.log10((4/3*math.pi*RH**3/float(v))/(math.pi*RH**2)),(9*rs/(4*float(t)**2))**(1/3)*lP))
a=vals['4 pi^2/3']; b=vals['2 pi^2']
ok(sp.simplify(a[0]-3/sp.pi**2)==0 and sp.simplify(b[0]-2/sp.pi**2)==0,'theta_max = 3/pi^2 or 2/pi^2')
ok(sp.simplify(a[1]-6/sp.pi**2)==0 and sp.simplify(b[1]-sp.Rational(8,3)/sp.pi**2)==0,'event density at the limit = 6/pi^2 or 8/(3 pi^2) per unit of four-volume')
ok(sp.simplify(a[2]-sp.Rational(3,2)/sp.pi**5)==0 and sp.simplify(b[2]-sp.Rational(2,3)/sp.pi**5)==0,'bounce density rho_m = 3/(2 pi^5) or 2/(3 pi^5) rho_P')
print('   capacity of the core = S_0 units: purifies the radiation only if beta = 1 (Parikh-Wilczek correlations), not thermal beta = 1.48')
