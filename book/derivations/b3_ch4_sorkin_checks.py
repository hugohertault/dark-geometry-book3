# Book 3, ch.4: causal sets and the everpresent Lambda.  (a) Lambda*sqrt(V4) along the LCDM history,
# (b) the size of a Sorkin-type Lambda from three-volume counting (Ch.3), (c) the project's results re-read.
import os as _os
HERE=_os.path.dirname(_os.path.abspath(__file__))+'/'
LIK=_os.environ.get('B3_LIKE',HERE+'likelihood')
import json, math, numpy as np
from scipy.integrate import quad, cumulative_trapezoid
ok=lambda c,m: print(('PASS ' if c else 'FAIL ')+m)
# LCDM best fit of the project's likelihood (mode-conforme/test-sorkin-desi/ref.json): h=0.6831, omc=0.1197
h=0.6831; ob=0.02236; omc=0.11968; Om=(omc+ob)/h**2; Or=4.15e-5/h**2*1.0; OL=1-Om-Or
# Planck units: H0 in 1/t_P
tP=5.391247e-44; Mpc=3.0857e22; H0=h*100e3/Mpc*tP
E=lambda a: math.sqrt(Om/a**3+Or/a**4+OL)
Lam=3*OL*H0**2            # Lambda in Planck units (l_P^-2)
lna=np.linspace(np.log(1e-9),np.log(4),40000); a=np.exp(lna)
Ha=np.array([H0*E(x) for x in a])
t=cumulative_trapezoid(1/Ha,lna,initial=0)+ (a[0]**2/(2*H0*math.sqrt(Or)))
eta=cumulative_trapezoid(1/(a*Ha),lna,initial=0)+a[0]/(H0*math.sqrt(Or))
def V4(i):
    # past light cone of an observer at index i: V = 4pi/3 int dt a^3 (eta_i - eta)^3
    f=a[:i+1]**3*(eta[i]-eta[:i+1])**3/Ha[:i+1]
    return 4*math.pi/3*np.trapezoid(f,lna[:i+1])
res={}
for z in (1100,10,2,1,0.5,0,-0.5):
    i=np.argmin(abs(a-1/(1+z))); v=V4(i); res[z]=Lam*math.sqrt(v)
    print('   z=%6.1f : Lambda sqrt(V4) = %.3e'%(z,res[z]))
ok(abs(res[0]-0.744)<0.03,'today Lambda0 sqrt(V0) = %.3f (continuum-lambda report: 0.744)'%res[0])
ok(res[1100]<1e-5 and res[-0.5]>2,'Lambda sqrt(V4) crosses 1 only now: the order-one value restates the coincidence')
# slope d ln(Lambda sqrt V)/d ln t today
i0=np.argmin(abs(a-1)); i1=np.argmin(abs(a-1.1))
print('   d ln(Lambda sqrt V)/d ln t today = %.2f'%((math.log(Lam*math.sqrt(V4(i1)))-math.log(Lam*math.sqrt(V4(i0))))/(math.log(t[i1])-math.log(t[i0]))))
# (b) three-volume counting (Ch.3): quanta created as a Poisson process on the clock slices.
#     delta w ~ sqrt(w), delta V4 ~ v_q sqrt(w) T ; Sorkin-type Lambda ~ 1/delta V4
vq=4*math.pi**2/3
V0=V4(i0); w_cone=V0/(t[i0]*vq)        # typical number of quanta on a slice of the past cone ~ V4/(T v_q)
dV_counting=vq*math.sqrt(w_cone)*t[i0]
dV_sorkin=math.sqrt(V0)
print('   V4(today) = 10^%.1f ; Sorkin dV ~ sqrt(V4) = 10^%.1f ; three-volume counting dV ~ 10^%.1f'%(math.log10(V0),math.log10(dV_sorkin),math.log10(dV_counting)))
print('   Lambda_obs = 10^%.1f ; Sorkin estimate 10^%.1f ; counting estimate 10^%.1f (Planck units)'%(math.log10(Lam),-math.log10(dV_sorkin),-math.log10(dV_counting)))
ok(math.log10(dV_counting)-math.log10(dV_sorkin)>25,'three-volume counting gives a fluctuating Lambda ~30 orders below the observed value')
# (c) the project's results, re-read from the stored json
P=_os.environ.get('B3_PROJECT','/mnt/project-files')+'/continuum-lambda/resultats/'
fp=json.load(open(P+'fit_p2.json')); print('   mean Lambda ~ V^-p : p_best = %.4f, chi2 = %.2f ; p=1/2: chi2 = %.0f'%(fp['pfree']['x'][2],fp['pfree']['chi2'],fp['half'][0]))
ok(fp['half'][0]-1422.03>1e5,'p = 1/2 (mean Sorkin) excluded by dchi2 > 1e5')
best=min(json.load(open(P+'smooth_%s_%s.json'%(dl,al)))['best'][0] for dl in (0,1,3,10,30) for al in ('0.03','0.1','0.3','1','3','10'))
print('   causal-memory smoothing: best chi2 over the grid = %.1f (dchi2 = %+.0f)'%(best,best-1422.03))
ok(best-1422.03>100,'no smoothed Sorkin history within dchi2 = 100 of LCDM')
S=_os.environ.get('B3_PROJECT','/mnt/project-files')+'/mode-conforme/test-sorkin-desi/'
zb=min(json.load(open(S+f))['best'][0] for f in ('scan_0.1_10.0.json','scan_0.3_10.0.json','scan_0.6_10.0.json','scan_0.1_100.0.json','scan_0.3_100.0.json'))
print('   raw everpresent Lambda switched on at z=10 or 100: best chi2 = %.1f (dchi2 = %+.0f)'%(zb,zb-1422.03))
