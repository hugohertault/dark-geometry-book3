# Dark Geometry, Book III, Chapter 9. (c) Hugo Hertault 2026, MIT License.
# Can the limiting expansion theta_max be fixed by the units of volume (Ch.3), and does the area law
# V_final = A/theta_max then give S_BH = A/4 ?  Planck units, ell = ell_P; both normalisations of the unit of three-volume.
import math
ok=lambda c,m: print(('PASS ' if c else 'FAIL ')+m)
v4=8*math.pi**2/3      # unit of four-volume (Ch.3)
res={}
for label,vq in (('4 pi^2/3',4*math.pi**2/3),('2 pi^2',2*math.pi**2)):
    print('   v_q = %s'%label)
    # events (creation or annihilation of units) per unit four-volume = |theta|/vq  (Ch.3)
    rules={'one event per unit of four-volume':v4,'one event per Planck four-volume':1.0,'one event per unit of three-volume per Planck time':vq}
    for name,cell in rules.items():
        thmax=vq/cell                     # |theta|/vq <= 1/cell
        N_over_A=1/(thmax*vq)             # units in V_final = A/theta_max
        print('     %-52s theta_max=%.4f  V_final=%.3f A  N=%.4f A  N/S_BH=%.4f'%(name,thmax,1/thmax,N_over_A,4*N_over_A))
    res[label]=(vq/v4,4*v4/vq**2,(vq**2/4)/v4)
ok(abs(res['4 pi^2/3'][0]-0.5)<1e-12 and abs(res['2 pi^2'][0]-0.75)<1e-12,'one event per unit of four-volume: theta_max = v_q/v_4 = 1/2 or 3/4')
ok(abs(res['4 pi^2/3'][1]-6/math.pi**2)<1e-12 and abs(res['2 pi^2'][1]-8/(3*math.pi**2))<1e-12,'the core then holds (4 v_4/v_q^2) S_BH = 0.608 or 0.270 S_BH, not S_BH')
# what rule gives exactly S_BH?  N = A/4 -> theta_max = 4/vq ; cell = vq^2/4, in units of four-volume: vq^2/(4 v4)
print('   N = S_BH requires one event per %.4f or %.4f units of four-volume'%(res['4 pi^2/3'][2],res['2 pi^2'][2]))
ok(abs(res['4 pi^2/3'][2]-math.pi**2/6)<1e-12 and abs(res['2 pi^2'][2]-3*math.pi**2/8)<1e-12,'matching S_BH at leading order needs one event per pi^2/6 = zeta(2) units of four-volume (*), or per 3 pi^2/8')
