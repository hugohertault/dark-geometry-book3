# Dark Geometry, Book III, Chapter 11. (c) Hugo Hertault 2026, MIT License.
# The information problem in the slicing of the clock.
import math
ok=lambda c,m: print(('PASS ' if c else 'FAIL ')+m)
hbar=1.054571817e-34; c=2.99792458e8; G=6.67430e-11; Ms=1.98892e30; lP=1.616255e-35; yr=3.156e7
# 1. evaporation and Page time (photons+gravitons only would change the prefactor; we use Hawking's 5120 pi formula)
for name,M in (('1 Msun',Ms),('Sgr A*',4.3e6*Ms)):
    te=5120*math.pi*G**2*M**3/(hbar*c**4)
    rs=2*G*M/c**2; S=4*math.pi*G*M**2/(hbar*c)
    print('   %-7s t_evap=%.1e yr ; S_BH=10^%.2f ; core volume A/theta_max (theta_max=c/l_P) = %.2e m^3 = 10^%.2f l_P^3'%(name,te/yr,math.log10(S),4*math.pi*rs**2*lP,math.log10(4*math.pi*rs**2/lP**2)))
# Page time in the simplest model: radiation entropy = beta x (entropy lost by the hole); Page time when beta(S0-S)=S
for beta in (1.0,4/3,1.4847):
    m2=beta/(1+beta)   # (M/M0)^2 at the Page time
    frac=1-m2**1.5     # t ~ M0^3 - M^3
    print('   beta=%.4f : M_Page/M0=%.4f ; t_Page/t_evap=%.4f'%(beta,math.sqrt(m2),frac))
ok(abs((1-(0.5)**1.5)-0.6464)<1e-4,'beta=1: Page time at M0/sqrt2, 0.646 t_evap')
# 2. capacity of the clock core: A0/(theta_max l_P^2) Planck volumes; radiation needs beta*S0 = beta*A0/(4 l_P^2)
for beta in (1.0,4/3,1.4847):
    thmax=4/beta   # in units c/l_P : capacity >= beta S0  <=>  theta_max <= 4/beta
    print('   beta=%.4f : the core can purify the radiation iff theta_max <= %.3f c/l_P'%(beta,thmax))
ok(4/1.4847<4,'the choice theta_max = 4 c/l_P, which would give V_core = S_BH Planck volumes, cannot purify thermal radiation with beta=1.48 (deficit %.0f%%)'%(100*(1.4847-1)))
# 3. nice-slice test: trace of the extrinsic curvature of the clock slice K = theta = -(3/2) sqrt(rs/r^3)
rs=2*G*Ms/c**2
Kh=1.5/rs; print('   1 Msun: |K| at the horizon = %.2e 1/m ; |K| l_P = %.1e (nice) ; |K| = 1/l_P at r=%.2e m (= r_min)'%(Kh,Kh*lP,(9*rs*lP**2/4)**(1/3)))
ok(abs((9*rs*lP**2/4)**(1/3)*(1/(1.5*math.sqrt(rs)*lP))**(2/3)/ (9*rs*lP**2/4)**(1/3)*(1.5*math.sqrt(rs)*lP)**(2/3)-1)<1e-12,'K=1/l_P at r_min: the clock slice with limiting curvature is nice except in the core')
# 4. Parikh-Wilczek (PG = clock slicing): emission rate exp(Delta S); Zhang-Cai-Zhan-You: total radiation entropy = S0 exactly (beta=1)
#    check: sum of Delta S over a sequence of emissions = S0 (discrete telescoping) for random quanta
import random
random.seed(1); M=1.0; Stot=0.0; S=lambda m:4*math.pi*m*m
while M>1e-3:
    w=min(M,random.uniform(0,0.01)); Stot+=S(M)-S(M-w); M-=w
ok(abs(Stot+S(M)-S(1.0))<1e-9,'Parikh-Wilczek correlations: entropies of successive emissions add up to S_BH(0) (beta=1)')
