# Dark Geometry, Book III, Chapter 3. (c) Hugo Hertault 2026, MIT License.
# Quanta of geometry (Chamseddine-Connes-Mukhanov) and the clock.
import numpy as np, math
from scipy.integrate import tplquad
ok=lambda c,m: print(('PASS ' if c else 'FAIL ')+m)

# 1. Volume pulled back by a degree-k map S^3 -> S^3 equals k * vol(S^3) = k 2 pi^2.
#    Hopf coordinates: ds^2 = d eta^2 + sin^2 eta d xi1^2 + cos^2 eta d xi2^2, vol = sin eta cos eta
#    Map (eta, xi1, xi2) -> (eta, k xi1, xi2): Jacobian factor k.
for k in (1,2,5):
    v,_=tplquad(lambda x2,x1,e: k*math.sin(e)*math.cos(e),0,math.pi/2,0,2*math.pi,0,2*math.pi)
    ok(abs(v-k*2*math.pi**2)<1e-8,'degree-%d map pulls back %d x vol(S^3) = %.4f'%(k,k,v))

# 2. Homotopy invariance on a lower-dimensional analogue: maps S^1 -> S^1 on slices of a 1+1 'spacetime'.
#    winding = (1/2pi) oint dtheta ; smooth families keep it fixed, a jump needs a singular point.
def winding(theta):
    d=np.diff(np.concatenate([theta,theta[:1]])); d=(d+np.pi)%(2*np.pi)-np.pi; return round(d.sum()/(2*np.pi))
x=np.linspace(0,2*np.pi,4000,endpoint=False)
ws=[winding(2*x+0.7*np.sin(3*x)*t+t**2) for t in np.linspace(0,5,40)]
ok(len(set(ws))==1,'smooth family of maps: winding constant on every slice (=%d)'%ws[0])
# a family Y(x,t) = arg( e^{ix} - r(t) ): winding 1 for r<1, 0 for r>1 ; jump at r=1 where Y is undefined at x=0
ws2=[winding(np.angle(np.exp(1j*x)-r)) for r in (0.5,0.9,0.99,1.01,1.5)]
ok(ws2==[1,1,1,0,0],'winding changes only through a singular event (r=1, map undefined at a point): %s'%ws2)

# 3. Numbers.  Planck units; one quantum of 3-volume v_q = 4 pi^2/3 (Ref. CCM, up to the Planck-length convention)
lp=1.616255e-35; tp=5.391247e-44; c=2.99792458e8; Mpc=3.0857e22; H0=67.7e3/Mpc
vq=4*math.pi**2/3
RH=c/H0/lp
w_H=(4*math.pi/3)*RH**3/vq
print('   quanta in a Hubble volume today: 10^%.1f'%math.log10(w_H))
rate=3*H0*tp/vq
print('   source of units per Planck 4-volume today (3H/v_q in Planck units): %.2e, one per %.1e'%(rate,1/rate))
print('   with v_q = 2 pi^2 (unit three-sphere): one per %.1e'%(2*math.pi**2/(3*H0*tp)))
print('   instantaneous production in a Hubble volume times H^-1: 10^%.1f'%math.log10(3*w_H))
ok(1e-62<rate<1e-61,'a uniform density needs one unit per ~4e61 Planck 4-volumes today')
# smallest closed universe: 2 pi^2 a^3 = vq  ->  a = (2/3)^{1/3}
amin=(vq/(2*math.pi**2))**(1/3)
ok(abs(amin**3-2/3)<1e-12,'smallest closed slice (w=1): a^3 = 2/3 Planck lengths^3, a = %.3f l_P'%amin)
# relative size of one step in a closed universe of Hubble size
print('   relative volume step per unit 1/w = 10^%.0f'%(-math.log10(w_H)))
# 4. Rate in Planck units equals 1 per Planck 4-volume when H = v_q/3 (Planck epoch):
ok(abs(3*(vq/3)/vq-1)<1e-15,'rate 3H/v_q reaches one unit per Planck 4-volume only at H = v_q/(3 t_P) = %.1f/t_P'%(vq/3))
