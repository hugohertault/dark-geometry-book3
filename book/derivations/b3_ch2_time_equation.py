# Dark Geometry, Book III, Chapter 2. (c) Hugo Hertault 2026, MIT License.
# the time equation of the clock and Lambda as a parameter or promoted momentum.
import math, sympy as sp
ok=lambda c,m: print(('PASS ' if c else 'FAIL ')+m)
hbar=1.054571817e-34; c=2.99792458e8; G=6.67430e-11; Mpc=3.0857e22
H0=67.7e3/Mpc; OL=0.69; Oc=0.26
# 1. minisuperspace: H = -p_a^2/(24 pi^2 a)/kappa... schematic check that with the clock (p_T = C) the constraint is linear in p_T
a,pa,pT,L=sp.symbols('a p_a p_T Lambda',positive=True); kap=sp.Symbol('kappa',positive=True)
Hgrav=-kap*pa**2/(24*sp.pi**2*a)+ (6*sp.pi**2/kap)*(-a+L*a**3/3)
Hc=Hgrav+pT   # clock dust: energy p_T enters linearly
sol=sp.solve(sp.Eq(Hc,0),pT)[0]
ok(sp.simplify(sol+Hgrav)==0,'with the clock the Hamiltonian constraint is linear in p_T: i hbar dPsi/dT = H_grav Psi (Schroedinger)')
T=sp.symbols('T')
V=sp.Function('V')(T)
Vol=2*sp.pi**2*a**3
Hrest=Hgrav+Vol*V
ok(sp.simplify(sp.solve(Hrest+pT,pT)[0]+Hrest)==0 and sp.simplify(-sp.diff(Hrest,T)+Vol*sp.diff(V,T))==0,'with potential: p_T=-H_rest, p_T dot=-V3 V prime')
# 2. unimodular: Lambda enters linearly too, conjugate to the four-volume time; the meaning depends on the phase space
ok(sp.diff(Hgrav,L)==2*sp.pi**2*a**3/kap,'Lambda enters linearly, multiplied by the three-volume divided by kappa: conjugate to unimodular time')
# 3. Lambda selected by states: no-boundary P ~ exp(+24pi^2/(hbar kappa Lambda)) -> peaks at Lambda -> 0+ ; max entropy e^{S_dS} same
f=lambda Lam: 24*math.pi**2/Lam
ok(f(1e-3)>f(1e-1)>f(1.0),'no-boundary / maximal-entropy weights increase monotonically as Lambda -> 0+: no selection of the observed value')
# 4. clock uncertainty on Lambda_eff = kappa V(phi): Delta V >= |dV/dphi| hbar/(2 Delta C), assume Delta p_T ~ C (dust energy of a Hubble volume)
rhoc=3*H0**2/(8*math.pi*G)*c**2; C=Oc*rhoc*(4/3)*math.pi*(c/H0)**3
dlnV=0.5*H0     # |d ln V/dt| of order H for the DESI reading of Ch.2 (rise and fall over a Hubble time)
frac=dlnV*hbar/(2*C)
SdS=math.pi*(c/(H0*math.sqrt(OL)))**2*c**3/(G*hbar)
print('   C(Hubble volume) = %.2e J ; conditional fractional lower scale ~ %.1e = 10^%.1f ; 1/S_dS = 10^%.1f'%(C,frac,math.log10(frac),-math.log10(SdS)))
ok(abs(math.log10(frac)+math.log10(SdS))<2,'conditional scale within two orders of 1/S_dS, no saturation implied')
