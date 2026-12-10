# Book 3, project 1: at which scale can the primitive-pair rule hold?  A cell of w quanta splits w = m + n between the two maps
# Y+ and Y- (m, n >= 0, uniform). Fraction of primitive splittings f(w) = #{m: gcd(m, w-m) = 1}/(w+1) = phi(w)/(w+1) (w >= 2), f(1)=1.
import math
ok=lambda c,m: print(('PASS ' if c else 'FAIL ')+m)
def phi(n):
    r=n; x=n; p=2
    while p*p<=x:
        if x%p==0:
            while x%p==0: x//=p
            r-=r//p
        p+=1
    if x>1: r-=r//x
    return r
def f(w): return sum(1 for m in range(0,w+1) if math.gcd(m,w-m)==1)/(w+1)
ok(all(abs(f(w)-(phi(w)/(w+1) if w>1 else 1.0))<1e-12 for w in range(1,200)),'f(w) = phi(w)/(w+1)')
print('   single quantum (w=1): f = %.3f  -> every cell primitive, density 1 per four-quantum, coefficient 6/pi^2 (not 1/4)'%f(1))
for W in (2,5,10,100,1000,10000):
    # cells of w quanta, w uniform in [1, W]; created quanta fraction = sum w f(w) / sum w
    num=sum(w*f(w) for w in range(1,W+1)); den=sum(range(1,W+1))
    print('   cells of 1..%-6d quanta: created fraction = %.4f   (6/pi^2 = %.4f)'%(W,num/den,6/math.pi**2))
ok(abs(sum(w*f(w) for w in range(1,10001))/sum(range(1,10001))-6/math.pi**2)<2e-3,'the fraction tends to 6/pi^2 only for coarse cells of many quanta')
# Hopf: a pair with gcd d factors (up to homotopy) through a common degree-d self-map of S^4: (Y+,Y-) ~ (s_d o Y'+, s_d o Y'-)
print('   Hopf degree theorem: non-primitive pairs are exactly those that factor through a common d-fold self-map of the sphere')
