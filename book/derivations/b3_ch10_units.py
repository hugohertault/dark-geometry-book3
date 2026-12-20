# Dark Geometry, Book III, Chapter 10. (c) Hugo Hertault 2026, MIT License.
# The counting model: normalisation of the volume units and the two intervals tau_* and tau_q.
import math
from scipy.integrate import dblquad, quad
ok=lambda c,m: print(('PASS ' if c else 'FAIL ')+m)
pi=math.pi
# 1. volumes of the unit spheres; the three-form (1/3!) eps Y dY dY dY on the identity map of S^3 has density sin^2(chi) sin(theta)
volS3=2*pi*dblquad(lambda th,chi: math.sin(chi)**2*math.sin(th),0,pi,0,pi)[0]
ok(abs(volS3-2*pi**2)<1e-9,'volume of the unit three-sphere = 2 pi^2 = %.6f'%volS3)
v4=8*pi**2/3
# slicing the unit four-sphere by its fifth coordinate s: volume per unit s = 2 pi^2 (1 - s^2); mean 4 pi^2/3, equator 2 pi^2
tot=quad(lambda s: 2*pi**2*(1-s**2),-1,1)[0]
ok(abs(tot-v4)<1e-9 and abs(tot/2-4*pi**2/3)<1e-9,'unit four-sphere: volume 8 pi^2/3; mean slice density 4 pi^2/3, equatorial 2 pi^2')
# 2. table of the chapter (ell = ell_P, sigma = 1): tau_* = v_q/4, tau_q = v4/v_q, in Planck times
tP=5.391247e-44
print('   %-22s %10s %10s %10s %10s %10s %10s'%('v_q','tau_*','tau_q','ratio','p','ell/ell_P','ratio(8pi)'))
rows={}
for name,vq in (('4 pi^2/3 (printed)',4*pi**2/3),('2 pi^2 (unit S^3)',2*pi**2)):
    ts=vq/4; tq=v4/vq; ratio=ts/tq; p=1/ratio; lp=math.sqrt(4*v4)/vq; r8=ratio*8*pi
    rows[name]=(ts,tq,ratio,p,lp,r8)
    print('   %-22s %10.4f %10.4f %10.4f %10.4f %10.4f %10.2f   tau_* = %.3e s'%(name,ts,tq,ratio,p,lp,r8,ts*tP))
a=rows['4 pi^2/3 (printed)']; b=rows['2 pi^2 (unit S^3)']
ok(abs(a[2]-pi**2/6)<1e-12 and abs(a[3]-6/pi**2)<1e-12,'printed constant: tau_*/tau_q = pi^2/6 = zeta(2), required fraction 6/pi^2')
ok(abs(b[2]-3*pi**2/8)<1e-12 and abs(b[3]-8/(3*pi**2))<1e-12,'unit three-sphere: tau_*/tau_q = 3 pi^2/8, required fraction 8/(3 pi^2) = %.4f'%b[3])
ok(abs(a[4]-math.sqrt(6)/pi)<1e-12 and abs(b[4]-math.sqrt(8/3)/pi)<1e-12,'ell/ell_P for tau_* = tau_q: %.4f and %.4f'%(a[4],b[4]))
ok(abs(a[5]-41.34)<0.01 and abs(b[5]-93.02)<0.01,'reduced Planck length: ratios %.2f and %.2f'%(a[5],b[5]))
# 3. p v_q^2 = 4 v4 (Newton's constant has dropped out)
ok(all(abs(rows[k][3]*vq**2-4*v4)<1e-9 for k,vq in (('4 pi^2/3 (printed)',4*pi**2/3),('2 pi^2 (unit S^3)',2*pi**2))),'tau_* = tau_q/p reads p v_q^2 = 4 v_4')
# 4. counts in a window tau_q, and the direction of a filter
ok(abs(4*v4/(4*pi**2/3)**2-6/pi**2)<1e-12 and abs(4*v4/(2*pi**2)**2-8/(3*pi**2))<1e-12,'units crossing in one tau_q: (6/pi^2) S_BH or (8/3pi^2) S_BH')
print('   filtering the crossings of a window tau_q by p = 6/pi^2 gives (6/pi^2)^2 S_BH = %.3f S_BH: fewer, not more'%((6/pi**2)**2))
# 5. a finite window on a light cone of flat space, A = 4 pi t^2: ratio of the exact count to the count at fixed area
x=1.0
fw=quad(lambda t: t**2,1,1+x)[0]/x; cw=quad(lambda t: t**2,1-x/2,1+x/2)[0]/x
ok(abs(fw-7/3)<1e-12 and abs(cw-13/12)<1e-12,'light cone, window equal to the age: 7/3 (forward) and 13/12 (centred)')
# 6. the Hubble sphere of a flat Friedmann universe, a ~ t^n: proper radius R = 1/H = t/n, comoving observers at R move at H R = 1,
#    so the sphere moves at v = |dR/dt - 1| = |1/n - 1| = |q| relative to them
for name,n,q in (('dust',2/3,0.5),('radiation',0.5,1.0)):
    ok(abs(abs(1/n-1)-q)<1e-12,'Hubble sphere, %s: speed of the cut = |q| = %.2f (%s)'%(name,q,'null' if q==1 else 'timelike'))
print('   de Sitter: R = 1/H constant, comoving observers cross it at the speed of light: |q| = 1, null')
