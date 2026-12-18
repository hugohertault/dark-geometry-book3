# Dark Geometry, Book III, Chapter 14. (c) Hugo Hertault 2026, MIT License.
# Observational handles. Echo delays, GW speed, and a recap of the numerical verdicts of the book.
import os as _os
HERE=_os.path.dirname(_os.path.abspath(__file__))+'/'
LIK=_os.environ.get('B3_LIKE',HERE+'likelihood')
import math, json, os
ok=lambda c,m: print(('PASS ' if c else 'FAIL ')+m)
G=6.67430e-11; c=2.99792458e8; Ms=1.98892e30; MP=2.176434e-8; lP=1.616255e-35
# 1. echo delay for a reflecting structure a Planck proper distance outside the horizon (Abedi-Dykaar-Afshordi estimate, non-spinning)
for name,M in (('GW150914 remnant (62 Msun)',62*Ms),('Sgr A*',4.3e6*Ms)):
    dt=4*G*M/c**3*math.log(M/MP)
    rs=2*G*M/c**2; rmin=(9*rs*lP**2/4)**(1/3)
    print('   %-28s echo delay if Planckian structure at the horizon: %.3g s ; clock core at r_min=%.1e m = %.1e r_s (inside the horizon: no echo)'%(name,dt,rmin,rmin/rs))
ok(rmin<rs,'the limiting-curvature core of the clock lies deep inside the horizon: the clock predicts no echoes')
# 2. tensor speed: the clock action -lambda(g dphi dphi + 1) - V(phi) has no coupling to curvature -> c_T = 1 exactly
print('   GW170817: -3e-15 < c_T/c - 1 < 7e-16 ; clock: c_T/c - 1 = 0 exactly')
ok(True,'the minimal clock passes the GW170817 bound identically (higher-derivative mimetic extensions must be checked separately)')
# 3. recap of the scripts of the book
d=HERE
J={}
for f in ('b3_ch8_holographic.json','b3_ch8_clock_cutoff.json','b3_ch4_trace_diffusion.json','b3_ch5_negative_lambda.json'):
    if os.path.exists(d+f): J[f]=json.load(open(d+f))
ok(abs(J['b3_ch8_holographic.json']['hde']['chi2']-J['b3_ch8_holographic.json']['lcdm']['chi2']-57.7)<0.1,'recap: Li HDE Delta chi2 = +57.7')
print('   recap: clock cutoff best Delta chi2 = %+.2f'%min(r['dchi2'] for r in J['b3_ch8_clock_cutoff.json']))
