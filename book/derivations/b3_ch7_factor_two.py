# Dark Geometry, Book III, Chapter 7. (c) Hugo Hertault 2026, MIT License.
# the factor of two between the no-boundary weight exp(-pi l C) and the static-patch weight exp(-2 pi l q).
import math, sympy as sp
ok=lambda c,m: print(('PASS ' if c else 'FAIL ')+m)
# 1. At the waist (a = l) of global de Sitter the static patches of two antipodal observers are the two hemispheres of S^3.
chi=sp.symbols('chi')
vol_hemi=4*sp.pi*sp.integrate(sp.sin(chi)**2,(chi,0,sp.pi/2)); vol_S3=4*sp.pi*sp.integrate(sp.sin(chi)**2,(chi,0,sp.pi))
ok(sp.simplify(vol_S3-2*sp.pi**2)==0 and sp.simplify(vol_hemi/vol_S3-sp.Rational(1,2))==0,'each static patch holds half of the S^3 waist')
# 2. Thermofield double: global state = sum_E e^{-beta E/2}|E>_L|E>_R, beta = 2 pi l, H_L = H_R ; total C = H_L + H_R = 2E
#    probability e^{-beta E} = e^{-beta C/2} = e^{-pi l C}: exactly the no-boundary weight of Ch.1
beta=2*sp.pi*sp.Symbol('l',positive=True); C=sp.Symbol('C',positive=True)
ok(sp.simplify(sp.exp(-beta*(C/2))-sp.exp(-sp.pi*sp.Symbol('l',positive=True)*C))==0,'TFD weight e^{-beta E} with E = C/2 per patch equals e^{-pi l C}')
# 3. Killing versus proper energy for homogeneous dust in a patch: q_K = int eps cos(chi) dV = (4/3pi) (C/2)
qK=4*sp.pi*sp.integrate(sp.sin(chi)**2*sp.cos(chi),(chi,0,sp.pi/2))/(2*sp.pi**2)   # in units of C (eps l^3 = C/2pi^2)
r=sp.nsimplify(qK/sp.Rational(1,2)); print('   homogeneous dust: Killing energy of a patch / proper energy of a patch = %s = %.4f'%(r,float(r)))
ok(sp.simplify(r-4/(3*sp.pi))==0,'for homogeneous dust q_Killing = (4/3pi)(C/2); for dust on the observer worldline q_Killing = C/2 exactly')
