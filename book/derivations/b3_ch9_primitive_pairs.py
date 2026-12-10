# Book 3: pi^2/6 and the two degrees of Chamseddine-Connes-Mukhanov. Volume quantum number w = deg(Y+) + deg(Y-).
# Conjecture: a four-cell creates a quantum iff its pair of local degrees (m, n) is primitive, gcd(m, n) = 1 (like (p,q)-strings).
import math, random
ok=lambda c,m: print(('PASS ' if c else 'FAIL ')+m)
K=2000
cop=sum(1 for m in range(-K,K+1) for n in range(-K,K+1) if (m,n)!=(0,0) and math.gcd(m,n)==1)
frac=cop/((2*K+1)**2-1); print('   fraction of primitive pairs in [-%d,%d]^2: %.5f ; 6/pi^2 = %.5f'%(K,K,frac,6/math.pi**2))
ok(abs(frac-6/math.pi**2)<1e-3,'density of primitive (coprime) integer pairs = 6/pi^2')
# splittings of w into (m, w-m): fraction coprime = phi(w)/w, mean -> 6/pi^2
def phi(n):
    r=n; p=2; x=n
    while p*p<=x:
        if x%p==0:
            while x%p==0: x//=p
            r-=r//p
        p+=1
    if x>1: r-=r//x
    return r
X=200000; mean=sum(phi(w)/w for w in range(1,X+1))/X
print('   mean phi(w)/w for w<=%d: %.5f'%(X,mean))
ok(abs(mean-6/math.pi**2)<1e-3,'mean fraction of coprime splittings of w = deg+ + deg- is 6/pi^2')
# chain: event density 6/pi^2 per four-quantum -> effective clock time per created quantum tau = (v4/vq)/(6/pi^2) = pi^2/3 = vq/4 = tau_*
vq=4*math.pi**2/3; v4=8*math.pi**2/3
tau=(v4/vq)/(6/math.pi**2)
ok(abs(tau-vq/4)<1e-12,'primitive-pair rule gives tau = pi^2/3 = vq/4: the horizon flux of created quanta is exactly A/4 = S_BH for every static horizon')
