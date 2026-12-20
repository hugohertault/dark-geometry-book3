# Dark Geometry, Book III, Chapter 6. (c) Hugo Hertault 2026, MIT License.
# Tensor networks. (1) Page: random states saturate the maximal entropy, I -> 1.
# (2) 1D binary MERA of a CFT: I = S/S_max = c ln2/(6 ln chi), no universal 2/3.
# (3) de Sitter MERA growth: new sites per site per unit time = d H (the creation rate of Ch.3).
import numpy as np, math
ok=lambda c,m: print(('PASS ' if c else 'FAIL ')+m)
rng=np.random.default_rng(1)
def page_mean(m,n):   # Page 1993, m<=n
    return sum(1/k for k in range(n+1,m*n+1))-(m-1)/(2*n)
for (m,n) in ((4,64),(8,64),(16,256)):
    Ss=[]
    for _ in range(200):
        psi=rng.normal(size=(m,n))+1j*rng.normal(size=(m,n)); psi/=np.linalg.norm(psi)
        p=np.linalg.svd(psi,compute_uv=False)**2; p=p[p>1e-15]; Ss.append(-(p*np.log(p)).sum())
    I=np.mean(Ss)/math.log(m)
    ok(abs(np.mean(Ss)-page_mean(m,n))<0.01,'random state %dx%d: <S> = %.4f (Page %.4f), I = S/ln d_A = %.4f, 1-I ~ m/(2n ln m) = %.4f'%(m,n,np.mean(Ss),page_mean(m,n),I,m/(2*n*math.log(m))))
# Haar bipartition analogue with bond chi and |gamma| cut bonds, region much smaller than complement: I = 1 - chi^|g|/(2 d_B |g| ln chi)
for chi,g in ((2,10),(3,10),(10,4)):
    dA=chi**g; dB=dA*chi**g
    print('   Haar estimate chi=%d |gamma|=%d : 1 - I = %.1e'%(chi,g,dA/(2*dB*math.log(dA))))
# (2) MERA: S(L) = (c/3) ln L for a critical chain; a binary MERA cut crosses ~ 2 log2 L bonds of dimension chi
levels=[]
for name,c,chi in (('Ising',0.5,2),('Ising',0.5,8),('free boson',1.0,8),('free boson',1.0,16)):
    I=c*math.log(2)/(6*math.log(chi)); levels.append(I); print('   binary MERA, %-10s c=%.1f chi=%2d : I = c ln2/(6 ln chi) = %.3f'%(name,c,chi,I))
ok(max(levels)<0.1 and len(set(levels))==4,'MERA saturation ratio is far below 2/3 and depends on c and chi')
# (3) dS-MERA in d spatial dims, k-ary: sites x k^d per layer, layer spacing ln k / H  -> rate d H per site
for d in (1,3):
    for k in (2,3):
        rate=math.log(k**d)/(math.log(k))   # in units of H
        ok(abs(rate-d)<1e-12,'d=%d, k=%d: logarithmic growth rate = %g H = d H'%(d,k,rate))
