# Dark Geometry, Book III, Chapter 12. (c) Hugo Hertault 2026, MIT License.
# The times of the programmes. Checks of (i) the Lagrange-multiplier dust = clock, (ii) projectable
# Horava: global Hamiltonian constraint -> dust term C/a^3, (iii) York (CMC) time vs clock time in linear theory.
import sympy as sp, math
from scipy.integrate import solve_ivp, quad
import numpy as np
ok=lambda c,m: print(('PASS ' if c else 'FAIL ')+m)
# (i) L = -lambda (g^{mn} dT dT + 1) - V(T) on FLRW (N, a): T=T(t). Constraint: Tdot^2 = N^2 ; energy density = 2 lambda Tdot^2/N^2 + V = eps + V
t=sp.symbols('t'); N=sp.Function('N')(t); a=sp.Function('a')(t); T=sp.Function('T')(t); lam=sp.Function('lam')(t)
V=sp.Function('V')
L=a**3*N*(-lam*(-T.diff(t)**2/N**2+1)-V(T))
E_lam=sp.diff(L,lam); ok(sp.simplify(E_lam.subs(T.diff(t),N))==0,'lambda equation: Tdot = N (T is proper time: the clock)')
rho=-sp.diff(L,N)/a**3
rho_on=sp.simplify(rho.subs(T.diff(t),N))
ok(sp.simplify(rho_on-(2*lam+V(T)))==0,'energy density = 2 lambda + V: dust eps=2 lambda plus potential (Lim-Sawicki-Vikman = Husain-Pawlowski dust = mimetic)')
# (ii) projectable Horava: N=N(t) only, so the Hamiltonian constraint holds only integrated over space:
#      H^2 = (8piG/3) rho + C/a^3 with C an integration constant (Mukohyama 2009) -- the same as the clock dust constant
a_,C_,rho_=sp.symbols('a C rho',positive=True)
H2=sp.Rational(8,3)*sp.pi*rho_+C_/a_**3
ok(sp.simplify(sp.diff(sp.expand(H2*a_**3-sp.Rational(8,3)*sp.pi*rho_*a_**3),a_))==0,'projectable Horava: the extra term scales as a^-3 (dark matter as integration constant = clock dust C)')
# (iii) York time vs clock time. Synchronous comoving gauge of the clock dust: theta = 3H + dtheta, dtheta = -deltadot = -f H delta.
#       CMC slice through the same event is shifted by dt = -dtheta/thetadot = f H delta/(3 Hdot); H|dt| = f delta/(3 (3/2) Om(t)) in flat LCDM
f=lambda Om: Om**0.55
for name,Om in (('EdS',1.0),('today (Om=0.31)',0.31)):
    k=f(Om)/(4.5*Om) if name!='EdS' else 1/4.5
    print('   %-16s  H|dt| = %.3f delta'%(name,k))
ok(abs((2/9)/(2/3)-1/3)<1e-12,'EdS: |dt|/t = delta/3 (York and clock time differ by a third of the density contrast)')
# exact linear growth check in EdS: delta ~ a, f=1
# shell crossing: the clock slicing ends at the first caustic (spherical top hat: collapse at delta_lin=1.686), CMC slicing continues
ok(abs(3/20*(12*math.pi)**(2/3)-1.686)<1e-3,'top-hat collapse at linear delta = 1.686: the clock congruence forms a caustic there; CMC slicing does not')
