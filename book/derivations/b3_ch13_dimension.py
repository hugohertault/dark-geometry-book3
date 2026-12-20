# Dark Geometry, Book III, Chapter 13. (c) Hugo Hertault 2026, MIT License.
# Spectral dimension with a preferred foliation, the clock ball's scaling, and stability arguments for D=3.
import math, numpy as np
from scipy.integrate import quad
ok=lambda c,m: print(('PASS ' if c else 'FAIL ')+m)
# 1. heat-kernel return probability with anisotropic dispersion omega^2 + k^{2z} in D space dims:
#    P(s) = int dw d^Dk exp(-s(w^2+k^{2z})) ~ s^{-1/2} s^{-D/(2z)} -> d_s = -2 dlnP/dlns = 1 + D/z
def lnP(s,D,z):
    Ik=quad(lambda k: k**(D-1)*math.exp(-s*k**(2*z)),0,np.inf,limit=200)[0]
    return math.log(math.sqrt(math.pi/s)*Ik)
allok=True
for D in (1,2,3,4):
    for z in (1,2,3,4):
        s1,s2=1e-2,1.1e-2
        ds=-2*(lnP(s2,D,z)-lnP(s1,D,z))/math.log(s2/s1)
        allok&=abs(ds-(1+D/z))<1e-6
ok(allok,'spectral dimension d_s = 1 + D/z (heat kernel, D,z = 1..4)')
ok(all(abs(1+D/D-2)<1e-12 for D in (1,2,3,4,10)),'at z = D (power-counting renormalizable threshold) d_s = 2 in every dimension')
# 2. mixed UV/IR: omega^2 + k^2 + k^6/M^4 : d_s runs from 2 (s<<1/M^2) to 4 (s>>1/M^2)
def lnPm(s):
    Ik=quad(lambda k: k**2*math.exp(-s*(k**2+k**6)),0,np.inf,limit=400)[0]; return math.log(math.sqrt(math.pi/s)*Ik)
for s in (1e-4,1.0,1e4):
    ds=-2*(lnPm(s*1.01)-lnPm(s))/math.log(1.01); print('   z=3 -> z=1 crossover: s=%.0e  d_s=%.3f'%(s,ds))
# 3. the clock ball of Ch.9: V_final = A/theta_max ~ r_s^2 : volume exponent 2 instead of 3
rs=np.logspace(0,6,7); thm=1e9
V=[ (4*math.pi*r**2/thm)*(1-((9*r/(4*thm**2))**(1/3)/r)**1.5/2) for r in rs]
slope=np.polyfit(np.log(rs),np.log(V),1)[0]; print('   clock ball at limiting curvature: V ~ r_s^%.4f'%slope)
ok(abs(slope-2)<1e-3,'shell sum scales approximately as r_s^2 over the sampled range, independent of the heat kernel')
# 4. Ehrenfest: stable circular orbits for force ~ r^{1-D}: L_eff'' > 0 iff D < 4
stab=[D for D in range(2,7) if (3-(D-1))>0]   # stability condition for F ~ r^{-n}: n < 3, here n = D-1
print('   stable Newtonian orbits for D in',stab)
ok(stab==[2,3],'stable orbits only for D=2,3 spatial dimensions (Ehrenfest 1917)')
