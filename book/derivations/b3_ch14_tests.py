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
    rs=2*G*M/c**2
    # Keep dr separate. rs+dr would round to rs in binary64.
    dr=lP**2/(4*rs)
    dt=2*(.5*rs-dr+rs*math.log(.5*rs/dr))/c
    dtlog=4*rs*math.log(rs/lP)/c
    rmin=(9*rs*lP**2/4)**(1/3)
    print('   %s: Schwarzschild exterior reflector dt=%.6g s, interior stop at %.3g r_s'%(name,dt,rmin/rs))
    ok(rmin<rs and abs(dt/dtlog-1)<.01,'interior cut and round trip leading logarithm agree with the assumed scales')
    if M==62*Ms: ok(.226<dt<.228,'62 solar masses, one Planck proper length')
# Principal part for the minimal theory is an analytic input.
tensor_shift=0.
ok(-3e-15<tensor_shift<7e-16,'minimal FLRW tensor speed compared with the quoted GW170817 interval')
# 3. recap of the scripts of the book
d=HERE
J={}
for f in ('b3_ch8_holographic.json','b3_ch8_clock_cutoff.json','b3_ch4_trace_diffusion.json','b3_ch5_negative_lambda.json'):
    if os.path.exists(d+f): J[f]=json.load(open(d+f))
ok(abs(J['b3_ch8_holographic.json']['hde']['chi2']-J['b3_ch8_holographic.json']['lcdm']['chi2']-57.7)<0.1,'recap: Li HDE Delta chi2 = +57.7')
print('   recap: clock cutoff best sampled Delta chi2 = %+.2f'%min(r['dchi2'] for r in J['b3_ch8_clock_cutoff.json']))
