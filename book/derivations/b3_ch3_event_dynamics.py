# Dark Geometry, Book III, Chapter 3. (c) Hugo Hertault 2026, MIT License.
# candidate dynamics of the creation/annihilation events of the quanta of geometry,
# tested against the holographic bounds. Planck units of the CCM construction: v4 = 8pi^2/3, vq = 4pi^2/3.
import math
from scipy.integrate import quad
ok=lambda c,m: print(('PASS ' if c else 'FAIL ')+m)
v4=8*math.pi**2/3; vq=4*math.pi**2/3
G=6.67430e-11; c=2.99792458e8; Ms=1.98892e30; lP=1.616255e-35
# Model A ("every four-quantum is an event", +-1 with a bias): net rate |theta|/vq = (p- - p+)/v4  ->  |theta| <= vq/v4 = 1/2.
# Entropy of the event record = (4-volume / v4) * H2(p). Black hole: 4-volume swept by the clock ball from the slice to r_min.
def fourvol(rs):
    # per shell r0: dV = 4 pi r0^2 dr0 (r/r0)^{3/2}, dtau = dr sqrt(r/rs)  ->  total (8 pi/27) rs^4 (r_min -> 0)
    return quad(lambda r0: 4*math.pi*r0**0.5/math.sqrt(rs)*r0**3/3,0,rs)[0]
ok(abs(fourvol(1.0)/(8*math.pi/27)-1)<1e-9,'four-volume swept by the clock ball inside the horizon = (8pi/27) r_s^4')
for name,M in (('1 Msun',Ms),('Sgr A*',4.3e6*Ms)):
    rs=2*G*M/c**2/lP; Smax=(8*math.pi/27)*rs**4/v4*math.log(2)   # near the horizon theta is tiny, p ~ 1/2, H2 ~ ln 2
    S=math.pi*rs**2
    print('   %-7s model A: entropy of the event record ~ 10^%.1f ; S_BH = 10^%.1f ; excess 10^%.1f'%(name,math.log10(Smax),math.log10(S),math.log10(Smax/S)))
    ok(Smax>S,'storing every independent unbiased sign at once would exceed S_BH for '+name)
# cosmology: per Hubble four-volume H^-4 vs de Sitter entropy pi/H^2
H=67.7e3/3.0857e22*0.83*lP/c   # H_Lambda in Planck units (sqrt(OL) H0)
print('   model A in de Sitter: record entropy per Hubble 4-volume 10^%.0f vs S_dS 10^%.0f'%(math.log10(H**-4/v4*math.log(2)),math.log10(math.pi/H**2)))
# Model B ("minimal": events only where the expansion requires, all of one sign): record is deterministic, entropy 0, rate |theta|/vq;
# no upper bound on theta follows from the rate, so theta_max is not fixed.
print('   model B (minimal, deterministic events): no bound on theta; theta_max undetermined')
# Holographic requirement: events independent only on a fraction f of cells: f <= S_BH/[(4-vol/v4) ln 2] ~ 1/r_s^2 -> correlated record
rs=2*G*Ms/c**2/lP; f=math.pi*rs**2/((8*math.pi/27)*rs**4/v4*math.log(2))
print('   independent fraction allowed for 1 Msun: f <= 10^%.1f  (~ 1/r_s^2 in Planck units)'%math.log10(f))
ok(abs(f*rs**2-math.pi*v4*27/(8*math.pi*math.log(2)))/(f*rs**2)<1e-9,'fmax = 27 v4/(8 r_s^2 ln 2) for independent signs stored simultaneously')
