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
    J=mp.quad(lambda r: 1/(-u(r)), [rt if Q>0 else 0, rp])     # int dr0/|u(r0)| over the flat clock ball inside r_+
    V=4*mp.pi*rl**2*(-u(rl))*J
    N=V/vq; S=mp.pi*rp**2
    return float(N/S), float(rl), float(rt)
r0,_,_=ratio(10**6,0); print('   Schwarzschild M=1e6: N/S = %.6f'%r0)
ok(abs(r0-1)<1e-3,'Schwarzschild: N = S_BH (Proposition bh-nobit)')
for q in (1e-3,0.1,0.5,0.9,0.999):
    r,rl,rt=ratio(10**6,q*10**6)
    print('   RN M=1e6, Q/M=%.3f : N/S = %.4f   (stop at r=%.4g, turning point r_t=%.4g)'%(q,r,rl,rt))
# analytic near-turning-point result: N/S = ((2/3) r+^2 + 2Q^2)/(4 M r+)
for q in (0.1,0.5,0.999):
    M=1.0; Q=q; rp=M+(M*M-Q*Q)**0.5
    print('   analytic Q/M=%.3f: %.4f'%(q,((2/3)*rp**2+2*Q*Q)/(4*M*rp)))
r,_,_=ratio(10**6,0.5*10**6)
ok(abs(r-1)>0.2,'charged black holes: N differs from S_BH (between 1/3 and 2/3): the principle does not transfer the 1/4 universally')
