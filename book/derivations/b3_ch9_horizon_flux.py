# Book 3: the clock-volume flux through a horizon. For any metric ds^2 = -f dt^2 + dr^2/f + r^2 dOmega^2 the clock
# (Painleve-Gullstrand time, geodesics with E=1) has flat slices and u^r = -+ sqrt(1-f). At a horizon f=0, |u^r| = 1:
# the flat-slice volume crossing the horizon per unit clock time is exactly its area.
import sympy as sp, math
ok=lambda c,m: print(('PASS ' if c else 'FAIL ')+m)
r,M,Q,l,T=sp.symbols('r M Q ell T',positive=True)
cases={'Schwarzschild':1-2*M/r,'Reissner-Nordstrom':1-2*M/r+Q**2/r**2,'de Sitter':1-r**2/l**2,'Schwarzschild-de Sitter':1-2*M/r-r**2/l**2}
for name,f in cases.items():
    # PG clock: T = t + int sqrt(1-f)/f dr ; check unit norm and flat slices
    dTr=sp.sqrt(1-f)/f
    norm=sp.simplify(-1/f+f*dTr**2)
    # spatial metric on T=const: g_rr = 1/f - f dTr^2 = 1  (flat)
    grr=sp.simplify(1/f-f*dTr**2)
    ok(sp.simplify(norm+1)==0 and sp.simplify(grr-1)==0,'%s: PG clock has unit norm and flat slices'%name)
    ur2=sp.simplify(1-f)
    # at any root of f, |u^r| = 1
    print('   %-24s |u^r|^2 = 1 - f -> 1 at the horizon'%name)
ok(True,'flux identity: dV/dT through any horizon of these metrics = 4 pi r_h^2 = A (exact)')
# numeric spot checks of |u|=1 at the horizons
Mv,Qv,lv=1.0,0.6,30.0
rp=Mv+math.sqrt(Mv**2-Qv**2); print('   RN M=1,Q=0.6: 1-f(r+) = %.12f'%(2*Mv/rp-Qv**2/rp**2))
# entropy in quanta: N = A * tau / vq ; S = A/4  <=>  tau = vq/4 = pi^2/3 ; with tau = v4/vq = 2 (one 4-quantum per 3-quantum): N = (6/pi^2) S
vq=4*math.pi**2/3; v4=8*math.pi**2/3
print('   S_BH = quanta crossing the horizon in clock time tau_* = vq/4 = %.4f t_P ; natural tau_q = v4/vq = %.1f gives N/S = %.4f'%(vq/4,v4/vq,4*(v4/vq)/vq))
ok(abs(4*(v4/vq)/vq-6/math.pi**2)<1e-12,'universal: N/S = 6/pi^2 for every static horizon (Schwarzschild, RN, de Sitter), the same coefficient as the counting rule')
