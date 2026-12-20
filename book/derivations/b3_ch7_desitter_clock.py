# Dark Geometry, Book III, Chapter 7. (c) Hugo Hertault 2026, MIT License.
# Comparison with the observer of the de Sitter static patch (CLPW 2022).
import math
ok=lambda c,m: print(('PASS ' if c else 'FAIL ')+m)
hbar=1.054571817e-34; c=2.99792458e8; G=6.67430e-11; kB=1.380649e-23; Mpc=3.0857e22
H0=67.7e3/Mpc; OL=0.69; Oc=0.26
ell=c/(H0*math.sqrt(OL))
rhoL=3*c**2/(8*math.pi*G*ell**2)          # kg/m^3
ok(abs(rhoL/(OL*3*H0**2/(8*math.pi*G))-1)<1e-12,'rho_Lambda = 3c^2/(8 pi G l^2)')
TdS=hbar*c/(2*math.pi*ell*kB); EdS=kB*TdS
Vp=4*math.pi/3*ell**3
print('   l = %.3e m ; T_dS = %.2e K ; k T_dS = %.2e J = %.2e eV'%(ell,TdS,EdS,EdS/1.602e-19))
# maximal-entropy state of CLPW: observer energy distribution ~ e^{-beta q}, <q> = k T_dS (one clock)
ratio=EdS/Vp/(rhoL*c**2)
print('   thermal clock energy per static patch / rho_Lambda c^2 = 10^%.1f'%math.log10(ratio))
ok(ratio<1e-120,'one thermal energy divided by reference vacuum energy < 1e-120')
# Euclidean periods: static-patch beta = 2 pi l ; no-boundary weight of Ch.1: |Psi_C|^2 ~ exp(-pi l C) -> temperature 1/(pi l)
ok(abs((2*math.pi*ell)/(math.pi*ell)-2)<1e-12,'Ch.1 small-energy exponent has formal temperature at 1/(pi l) = 2 T_dS: two different Euclidean times')
# entropy deficit of a patch containing dust energy E (first order): Delta S = 2 pi l E/(hbar c); S_dS = pi l^2 c^3/(G hbar)
SdS=math.pi*ell**2*c**3/(G*hbar)
E=Oc*3*H0**2/(8*math.pi*G)*c**2*Vp
dS=2*math.pi*ell*E/(hbar*c)
print('   S_dS = 10^%.2f ; Delta S / S_dS linear scale for present density, illustrative = %.3f ; rho_c/rho_Lambda = %.3f'%(math.log10(SdS),dS/SdS,Oc/OL))
ok(abs(dS/SdS-Oc/OL)<1e-9,'identity: Delta S/S_dS = rho_dust/rho_Lambda (first order)')
# the trace identity in de Sitter (reading A) and CLPW maximal entropy
w=-1; I_A=(1-3*w)/10
print('   trace identity in de Sitter, reading A: I = %.1f ; CLPW: empty de Sitter is the maximal-entropy state (no absolute I fixed)'%I_A)
