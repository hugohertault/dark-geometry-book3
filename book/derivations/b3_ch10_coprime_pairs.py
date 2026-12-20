# Dark Geometry, Book III, Chapter 10. (c) Hugo Hertault 2026, MIT License.
# Arithmetic of coprime pairs of degrees: cells of W units split as (k, W-k).
import math
ok=lambda c,m: print(('PASS ' if c else 'FAIL ')+m)
K=2000
cop=sum(1 for m in range(-K,K+1) for n in range(-K,K+1) if (m,n)!=(0,0) and math.gcd(m,n)==1)
frac=cop/((2*K+1)**2-1); print('   fraction of coprime pairs in [-%d,%d]^2: %.5f ; 6/pi^2 = %.5f'%(K,K,frac,6/math.pi**2))
ok(abs(frac-6/math.pi**2)<1e-3,'density of coprime integer pairs = 6/pi^2')
def phi(n):
    r=n; p=2; x=n
    while p*p<=x:
        if x%p==0:
            while x%p==0: x//=p
            r-=r//p
        p+=1
    if x>1: r-=r//x
    return r
# fixed size, uniform splitting: fraction phi(w)/(w+1) for w >= 2, 1 for w = 1
f=lambda w: 1.0 if w==1 else phi(w)/(w+1)
ok(all(abs(f(w)-sum(1 for k in range(w+1) if math.gcd(k,w-k)==1)/(w+1))<1e-12 for w in range(1,300)),'fixed size w>1 (w=1 handled separately): coprime fraction = phi(w)/(w+1)')
print('   fixed sizes: w=9001 (prime) %.4f ; w=30030 (primorial) %.4f ; w=38 %.4f (=18/39)'%(f(9001),f(30030),f(38)))
ok(f(9001)>0.999 and abs(f(30030)-0.1918)<1e-4 and abs(f(38)-18/39)<1e-12,'finite examples: 0.9998 at a prime, 0.19 at a primorial')
# Poisson sizes of mean N: the three quantities of the chapter
def poisson(N,wmax):
    lw=[-N+w*math.log(N)-math.lgamma(w+1) for w in range(wmax+1)]
    return [math.exp(x) for x in lw]
def three(N,parity=None):
    wmax=int(N+12*math.sqrt(N)+30); P=poisson(N,wmax)
    if parity is not None:
        P=[p if w%2==parity else 0.0 for w,p in enumerate(P)]; s=sum(P); P=[p/s for p in P]
    EI=sum(P[w]*f(w) for w in range(1,wmax+1)); EW=sum(P[w]*w for w in range(wmax+1)); EWI=sum(P[w]*w*f(w) for w in range(1,wmax+1))
    return EI,EI/EW,EWI/EW
L=6/math.pi**2
for N in (100,1000):
    a,b,c=three(N); print('   Poisson mean %-5d: E[I] = %.6f ; E[I]/E[W] = %.6f ; E[WI]/E[W] = %.6f'%(N,a,b,c))
a,b,c=three(100)
ok(abs(a-0.602940)<2e-6 and abs(c-0.603250)<2e-6 and b<=1/100,'N = 100: fraction of coprime cells 0.6029, volume fraction 0.6033, coprime cells per unit <= 1/N')
a,b,c=three(1000)
ok(abs(a-L)<1e-3 and abs(c-L)<1e-3,'N = 1000: both fractions within 0.001 of 6/pi^2')
ce=three(1000,0)[2]; co=three(1000,1)[2]
print('   sizes conditioned on parity (N = 1000): even %.6f (4/pi^2 = %.6f) ; odd %.6f (8/pi^2 = %.6f)'%(ce,4/math.pi**2,co,8/math.pi**2))
ok(abs(ce-4/math.pi**2)<1e-3 and abs(co-8/math.pi**2)<1e-3,'even sizes: 4/pi^2 ; odd sizes: 8/pi^2')
thr=max(N for N in range(1,1001) if abs(three(N)[2]-L)>0.01*L)+1
ok(thr==96,'volume fraction within one per cent of 6/pi^2 on integer grid N = %d through 1000'%thr)
