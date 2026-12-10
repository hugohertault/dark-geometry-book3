# Book 3, ch.9 follow-up: can the limiting expansion theta_max be fixed by the quanta of geometry (Ch.3), and does
# the area law V_final = A/theta_max then give S_BH = A/4 ?  Planck units of the CCM construction.
import math
ok=lambda c,m: print(('PASS ' if c else 'FAIL ')+m)
v4=8*math.pi**2/3      # four-volume quantum (CCM, Ch.3)
vq=4*math.pi**2/3      # three-volume quantum on a clock slice (Ch.3)
# events (creation/annihilation of quanta) per unit four-volume = |theta|/vq  (Ch.3)
rules={'one event per 4-volume quantum':v4,'one event per Planck 4-volume':1.0,'one event per 3-quantum per Planck time':vq}
for name,cell in rules.items():
    thmax=vq/cell                     # |theta|/vq <= 1/cell
    N_over_A=1/(thmax*vq)             # quanta in V_final = A/theta_max
    print('   %-42s theta_max=%.4f  V_final=%.3f A  N_quanta=%.4f A  N/S_BH=%.4f'%(name,thmax,1/thmax,N_over_A,4*N_over_A))
r=4/(1/(0.5*vq)); ok(abs(4*1/(0.5*vq)-6/math.pi**2)<1e-12,'natural rule (one event per 4-quantum): theta_max = 1/2, N = (6/pi^2) S_BH = 0.608 S_BH, not S_BH')
# what rule gives exactly S_BH?  N = A/4 -> theta_max = 4/vq ; cell = vq/theta_max = vq^2/4 ; in 4-quanta: cell/v4
cell=vq**2/4; print('   N = S_BH requires one event per %.4f Planck 4-volumes = %.4f four-volume quanta'%(cell,cell/v4))
ok(abs(cell/v4-math.pi**2/6)<1e-12,'exactly S_BH needs one event per pi^2/6 = zeta(2) four-quanta (numerical coincidence *)')
