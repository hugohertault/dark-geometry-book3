# Dark Geometry, Book III, Chapter 11. (c) Hugo Hertault 2026, MIT License.
# The information problem in the slicing of the clock.
import math
ok=lambda c,m: print(('PASS ' if c else 'FAIL ')+m)
hbar=1.054571817e-34; c=2.99792458e8; G=6.67430e-11; Ms=1.98892e30; lP=1.616255e-35; yr=3.156e7
# 1. evaporation and Page time (photons+gravitons only would change the prefactor; we use Hawking's 5120 pi formula)
for name,M in (('1 Msun',Ms),('Sgr A*',4.3e6*Ms)):
    te=5120*math.pi*G**2*M**3/(hbar*c**4)
    rs=2*G*M/c**2; S=4*math.pi*G*M**2/(hbar*c)
    print('   %-7s t_evap=%.1e yr ; S_BH=10^%.2f ; hypothetical volume cA/theta_max (theta_max=c/l_P) = %.2e m^3 = 10^%.2f l_P^3'%(name,te/yr,math.log10(S),4*math.pi*rs**2*lP,math.log10(4*math.pi*rs**2/lP**2)))
# Page time in the simplest model: radiation entropy = beta x (entropy lost by the hole); Page time when beta(S0-S)=S
for beta in (1.0,4/3,1.4847):
    m2=beta/(1+beta)   # (M/M0)^2 at the Page time
    frac=1-m2**1.5     # t ~ M0^3 - M^3
    print('   beta=%.4f : M_Page/M0=%.4f ; t_Page/t_evap=%.4f'%(beta,math.sqrt(m2),frac))
ok(abs((1-(0.5)**1.5)-0.6464)<1e-4,'beta=1: Page time at M0/sqrt2, 0.646 t_evap')
# 2. Necessary capacity under the remnant assumptions. One nat per Planck volume.
for gamma in (1.0,4/3,1.4847):
    thmax=4/gamma
    print('   gamma=%.4f: necessary theta_max <= %.3f c/l_P'%(gamma,thmax))
gap=1-1/1.4847
ok(.326<gap<.327,'capacity S0 falls short of 1.4847 S0 by %.2f%% of the requirement'%(100*gap))
# 3. nice-slice test: trace of the extrinsic curvature of the clock slice K = theta = -(3/2) sqrt(rs/r^3)
rs=2*G*Ms/c**2
Kh=1.5/rs; print('   1 Msun: |K| at the horizon = %.2e 1/m ; |K| l_P = %.1e (nice) ; |K| = 1/l_P at r=%.2e m (= r_min)'%(Kh,Kh*lP,(9*rs*lP**2/4)**(1/3)))
rstop=(9*rs*lP**2/4)**(1/3)
ok(abs(1.5*math.sqrt(rs/rstop**3)*lP-1)<1e-12,'|K| l_P = 1 at r_min, trace check only')
# 4. Test telescoping of entropy differences including the remaining hole.
import random
random.seed(1); M=1.0; Stot=0.0; S=lambda m:4*math.pi*m*m
while M>1e-3:
    w=min(M,random.uniform(0,0.01)); Stot+=S(M)-S(M-w); M-=w
ok(abs(Stot+S(M)-S(1.0))<1e-9,'sum of Bekenstein-Hawking decreases plus final entropy equals initial entropy')
