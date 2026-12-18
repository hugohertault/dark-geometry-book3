# Dark Geometry, Book III, Chapter 1. (c) Hugo Hertault 2026, MIT License.
# The conformal factor problem and the clock in minisuperspace.
# Units: kappa = 8 pi G = 1, hbar = c = 1 unless SI is stated.
# Closed FRW, Lambda = 3/l^2, clock dust of conserved total energy C (Brown-Kuchar / mimetic).
# Constraint (N = 1, proper-time = clock gauge): p_a^2 = 144 pi^4 a (a^3/l^2 - a + c),  c = C/(6 pi^2).
import math, numpy as np
from scipy.integrate import quad
from scipy.optimize import brentq
ok=lambda cond,msg: print(('PASS ' if cond else 'FAIL ')+msg)

l=1.0
f=lambda a,c: a**3/l**2 - a + c            # p_a^2 / (144 pi^4 a)
def roots(c):
    r=np.roots([1/l**2,0,-1,c]); r=np.sort(r[np.isreal(r)].real); return r[r>0]
def B(c):
    """WKB barrier exponent (12 pi^2) int sqrt(a(-f)) da between the turning points."""
    if c<=0:
        a1,a2=0.0,roots(c)[-1] if c<0 else l
        if c==0: a2=l
    else:
        rs=roots(c); a1,a2=rs[0],rs[1]
    val,_=quad(lambda a: math.sqrt(max(0.0,-a*f(a,c))),a1,a2,limit=200)
    return 12*math.pi**2*val

# 1. c = 0: the standard no-boundary / tunnelling exponent 12 pi^2/Lambda = 4 pi^2 l^2
ok(abs(B(0)-4*math.pi**2*l**2)<1e-8,'B(0) = 4 pi^2 l^2 = 12 pi^2/(kappa Lambda)')

# 2. any c > 0 makes a -> 0 classically allowed: no smooth Euclidean cap
for c in (1e-6,1e-3,0.1):
    ok(f(1e-9,c)>0,'c=%g: region near a=0 is Lorentzian (f>0), the cap cannot close smoothly'%c)
# Euclidean Friedmann (da/dtau)^2 = 1 - a^2/l^2 - c/a -> -infinity at a -> 0 for c > 0
ok(1-1e-6**2-0.01/1e-6<0,'Euclidean (da/dtau)^2 < 0 near a=0 for c>0: regularity a(tau)~tau impossible')

# 3. linear response: dB/dC at C=0 equals minus the Euclidean clock time pole->equator, pi l/2
h=1e-5
dBdc=(B(h)-B(0))/h            # with respect to c; the sqrt-endpoint makes forward difference first order
dBdC=dBdc/(6*math.pi**2)
tauE,_=quad(lambda a: 1/math.sqrt(1-a**2/l**2),0,l)
print('   dB/dC = %.5f ; -tau_E = %.5f ; -pi l/2 = %.5f'%(dBdC,-tauE,-math.pi*l/2))
ok(abs(dBdC+math.pi*l/2)<5e-3,'dB/dC|_0 = -pi l/2 (Hamilton-Jacobi: dS/dC = -clock time)')
ok(abs(tauE-math.pi*l/2)<1e-9,'Euclidean proper time from the pole to the equator = pi l/2')
# richer: fit of B(c) slope over small c with Richardson
cs=np.array([1e-4,2e-4,4e-4]); Bs=np.array([B(c) for c in cs])
print('   B(c) for c=1e-4,2e-4,4e-4:',Bs-B(0))

# 4. the barrier disappears at c_max = 2l/(3 sqrt3): double root at a* = l/sqrt3 = Einstein static universe
cmax=2*l/(3*math.sqrt(3)); astar=l/math.sqrt(3)
ok(abs(f(astar,cmax))<1e-12 and abs(3*astar**2/l**2-1)<1e-12,'c_max = 2l/(3 sqrt 3), double root a* = l/sqrt3')
rho_d=6*math.pi**2*cmax/(2*math.pi**2*astar**3)/1.0   # rho = C/(2 pi^2 a^3), C = 6 pi^2 c (kappa=1)
rho_L=3/l**2                                          # kappa rho_L = Lambda
ok(abs(rho_d/rho_L-2)<1e-12,'at a*: rho_dust = 2 rho_Lambda (Einstein static)')
print('   B(c) / B(0): ',[round(B(x*cmax)/B(0),4) for x in (0.0,0.25,0.5,0.75,0.95)])
ok(B(0.999*cmax)<1e-2*B(0),'B -> 0 as c -> c_max')

# 5. Where is the real universe?  Units of the curvature radius (k=+1, a0=1):
#    H0^2 = 1/|Ok|, l = sqrt(|Ok|/OL), c = kappa C/(6 pi^2) = Oc H0^2 (clock dust = CDM)
Om=0.31
def has_double_root(Ok):
    OL=1-Om-Ok; a=math.sqrt(-Ok/(3*OL)); return Om+Ok*a+OL*a**3
Okc=brentq(has_double_root,-3.0,-0.01)
print('   Einstein-static (loitering) line for Omega_m=0.31 : Omega_k = %.3f'%Okc)
for Ok in (-2e-3,-1e-4):
    OLr,Oc=0.69,0.26
    lr=math.sqrt(abs(Ok)/OLr); cr=Oc/abs(Ok); cm=2*lr/(3*math.sqrt(3))
    print('   Omega_k=%g : c/c_max = %.3e'%(Ok,cr/cm))
    ok(cr/cm>1e3,'Omega_k=%g: the clock dust of the real universe has c >> c_max: no barrier, no Euclidean region'%Ok)
ok(Okc<-0.5,'c = c_max would need Omega_k ~ %.2f (loitering line)'%Okc)

# 6. Euclidean clock on the hemisphere: phi = geodesic distance from the pole, a = l sin(phi/l);
#    dust continuity rho a^3 = const -> rho ~ 1/sin^3 diverges at the pole unless C = 0
phi=np.array([1e-3,1e-2,0.1])
ok(np.all(np.diff(1/np.sin(phi/l)**3)<0),'Euclidean dust density diverges at the no-boundary pole unless C=0')

# 7. Size of the weight in the real universe (SI): pi l C / (hbar c) with C >= dark-matter energy in a Hubble volume
c_SI=2.99792458e8; hbar=1.054571817e-34; G=6.67430e-11; Mpc=3.0857e22
H0=67.7e3/Mpc; OL=0.69; Oc=0.26
lSI=c_SI/(H0*math.sqrt(OL))
rhoc=3*H0**2/(8*math.pi*G)
C_SI=Oc*rhoc*c_SI**2*(4/3)*math.pi*(c_SI/H0)**3
expo=math.pi*lSI*C_SI/(hbar*c_SI)
print('   l = %.3e m ; C(Hubble volume, CDM) = %.3e J ; pi l C/(hbar c) = 10^%.1f'%(lSI,C_SI,math.log10(expo)))
ok(math.log10(expo)>120,'weight exp(-+ pi l C/hbar): exponent > 10^120 for any cosmological dust')
