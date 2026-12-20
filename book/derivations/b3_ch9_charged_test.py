# Dark Geometry, Book III, Chapter 9. (c) Hugo Hertault 2026, MIT License.
# test of "no bit without a quantum" on Reissner-Nordstrom black holes (G=c=1, Planck units).
# Clock = generalized Painleve-Gullstrand time (geodesics from rest at infinity, E=1): flat slices, u^r = -sqrt(2M/r - Q^2/r^2).
# Stationary flow: comoving shell volume ~ r^2 |u^r|; theta = (1/r^2) d(r^2 u^r)/dr. Each shell stops where |theta| = theta_max.
import mpmath as mp
mp.mp.dps=50
ok=lambda c,m: print(('PASS ' if c else 'FAIL ')+m)
thmax=mp.mpf(3)/mp.pi**2; vq=mp.mpf(4)*mp.pi**2/3
def ratio(M,Q):
    M=mp.mpf(M); Q=mp.mpf(Q)
    rp=M+mp.sqrt(M**2-Q**2); rt=Q**2/(2*M)
    u=lambda r: -mp.sqrt(2*M/r-Q**2/r**2)
    th=lambda r: mp.diff(lambda x: x**2*u(x), r)/r**2
    # find r_lim in (rt, rp): |theta| = thmax (theta increases in magnitude towards rt)
    lo=rt*(1+mp.mpf(10)**-40) if Q>0 else mp.mpf(10)**-30; hi=rp
    f=lambda r: -th(r)-thmax
    a,b=lo,hi
    for _ in range(400):
        m=(a+b)/2
        if f(m)>0: a=m
        else: b=m
    rl=(a+b)/2
    # Keep the initial volume on [rt,rl]. For the shells outside,
    # integrate dr/|u| analytically using y=sqrt(2 M r-Q^2).
    def F(r):
        y=mp.sqrt(2*M*r-Q*Q)
        return (y**3/3+Q**2*y)/(2*M**2)
    J=F(rp)-F(rl)
    V=4*mp.pi*((rl**3-rt**3)/3+rl**2*(-u(rl))*J)
    assert abs(f(rl))<mp.mpf('1e-22')
    assert abs(J/mp.quad(lambda r: 1/(-u(r)), [rl, rp])-1)<mp.mpf('1e-20')
    N=V/vq; S=mp.pi*rp**2
    return float(N/S), float(rl), float(rt)
r0,rl0,_=ratio(10**6,0)
ref=1-.5*(rl0/(2e6))**1.5
print('   Schwarzschild M=1e6: N/S = %.10f'%r0)
ok(abs(r0-ref)<1e-13 and r0<1,'Schwarzschild with retained central volume: finite-radius correction')
for q in (1e-3,0.1,0.5,0.9,0.999):
    r,rl,rt=ratio(10**6,q*10**6)
    rp=1+mp.sqrt(1-q*q)
    asym=float((rp**2/3+q*q)/(2*rp))
    print('   Q/M=%.3f: N/S=%.8f   r_stop=%.8g  r_t=%.8g  fixed-charge asymptote=%.6f'%(q,r,rl,rt,asym))
    if q>=.1:ok(abs(r-asym)<.0001,'turning-point approximation at Q/M=%.3f'%q)
    else:ok(r>.99,'small-charge counterexample to an unconditional 2/3 upper bound')
