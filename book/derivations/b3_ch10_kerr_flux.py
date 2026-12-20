# Dark Geometry, Book III, Chapter 10. (c) Hugo Hertault 2026, MIT License.
# the clock flux through the Kerr(-Newman) horizon. Doran (2000) form of Kerr: t is the proper time of observers
# falling from rest at infinity with zero angular momentum. (The Doran volume element is computed from the induced metric.)
import sympy as sp
ok=lambda c,m: print(('PASS ' if c else 'FAIL ')+m)
t,r,th,ph=sp.symbols('t r theta phi',real=True); M,a,Q=sp.symbols('M a Q',positive=True)
rho2=r**2+a**2*sp.cos(th)**2; rho=sp.sqrt(rho2); R2=r**2+a**2
def doran(F):   # F = 2Mr - Q^2 (Kerr-Newman); Kerr: Q=0
    beta=sp.sqrt(F)/rho
    w=[0,0,0,0]  # one-form  (rho/sqrt(R2)) dr + beta (dt - a sin^2 dphi)
    w[0]=beta; w[1]=rho/sp.sqrt(R2); w[3]=-beta*a*sp.sin(th)**2
    g=sp.zeros(4)
    g[0,0]=-1
    for i in range(4):
        for j in range(4): g[i,j]+=w[i]*w[j]
    g[2,2]+=rho2; g[3,3]+=R2*sp.sin(th)**2
    return g
X=[t,r,th,ph]
for name,F in (('Kerr',2*M*r),('Kerr-Newman',2*M*r-Q**2)):
    g=doran(F); gi=sp.simplify(g.inv())
    ok(sp.simplify(gi[0,0]+1)==0,'%s: g^{tt} = -1, the Doran time t is a clock (unit-norm gradient)'%name)
    hij=sp.Matrix(3,3,lambda i,j: g[i+1,j+1])
    # g_ij on the slice includes w_i w_j; check: the Doran slice metric is h_ij = g_ij. Compare with flat after verifying Riemann=0 is heavy;
    # instead verify the known Doran statement: g_ij - w_i w_j = flat oblate metric, and the slice metric used for volumes is hf
    # (Doran's form is written as -dt^2 + (w)^2 + ...; the t=const slice metric is (w_spatial)^2 + rho^2 dth^2 + R2 sin^2 dph^2)
    # proper volume element on the slice:
    detS=sp.simplify(hij.det())
    # clock velocity u^mu = -g^{mu nu} d_nu t = -g^{mu t}
    ur=sp.simplify(-gi[1,0]); print('   %s: u^r = %s'%(name,sp.simplify(ur)))
    # volume flux across r = const per unit t: int sqrt(det h) |u^r| dth dph  (u^t = 1)
    integrand=sp.simplify(sp.sqrt(detS)*(-ur))
    print('   %s: sqrt(h)|u^r| = %s'%(name,integrand))
    flux=sp.integrate(sp.integrate(integrand,(th,0,sp.pi)),(ph,0,2*sp.pi))
    rp=sp.solve(sp.Eq(R2-F,0),r); rp=[x for x in rp if x.is_positive is not False][-1]
    A=4*sp.pi*(rp**2+a**2)
    ok(sp.simplify(flux.subs(r,rp)-A)==0,'%s: clock-volume flux through the horizon per unit clock time = A = 4 pi (r+^2 + a^2), for parameters admitting a horizon'%name)
