# Dark Geometry, Book III, Chapter 5. (c) Hugo Hertault 2026, MIT License.
# The same observer counts with a flat prior over BOTH signs of Lambda.
# Integrates the background and the growth in cosmic (clock) time, through the turnaround and the crunch for Lambda<0.
import os as _os
HERE=_os.path.dirname(_os.path.abspath(__file__))+'/'
LIK=_os.environ.get('B3_LIKE',HERE+'likelihood')
import numpy as np, json, math, importlib.util, sys
from scipy.integrate import solve_ivp
from scipy.special import erfc
ok=lambda c,m: print(('PASS ' if c else 'FAIL ')+m)
spec=importlib.util.spec_from_file_location('m5',HERE+'b3_ch5_diamond_measure.py')
src=open(HERE+'b3_ch5_diamond_measure.py').read().split('out=[]')[0]
g={'__file__':HERE+'b3_ch5_diamond_measure.py'}; exec(src,g)
sigM,Om,OL,H0,Dnow=g['sigM'],g['Om'],g['OL'],g['H0'],g['Dnow']
def hist_t(s,tmax=400.0):
    """y = [a, adot, D, Ddot, eta] in Gyr units; matter + s*OL vacuum (flat)."""
    a0=1e-3; t0=2/(3*H0*math.sqrt(Om))*a0**1.5
    y0=[a0,H0*math.sqrt(Om/a0+s*OL*a0**2),a0,H0*math.sqrt(Om/a0),2/(H0*math.sqrt(Om))*math.sqrt(a0)]
    def f(t,y):
        a,ad,D,Dd,eta=y; H=ad/a
        return [ad, H0**2*a*(-Om/(2*a**3)+s*OL), Dd, -2*H*Dd+1.5*H0**2*Om/a**3*D, 1/a]
    crunch=lambda t,y: y[0]-a0; crunch.terminal=True; crunch.direction=-1
    big=lambda t,y: y[0]-1e4; big.terminal=True; big.direction=1     # de Sitter tail: growth frozen, stop
    sol=solve_ivp(f,(t0,tmax),y0,events=[crunch,big],max_step=0.05,rtol=1e-8,atol=1e-12,dense_output=True)
    return sol
def weights(region,Mth=1e12,delay=3.0,dc=1.686):
    sg0=sigM(Mth); tg=np.linspace(0.05,400,8000)
    rows=[]
    for sign in (+1,-1):
        for s_abs in np.logspace(-2.5,2.5,160):
            s=sign*s_abs; sol=hist_t(s); tend=sol.t[-1]
            m=tg<tend; t=tg[m]; Y=sol.sol(t); a,ad,D,Dd,eta=Y
            H=ad/a; OLz=s*OL/(Om/a**3+s*OL)
            F=erfc(dc/(np.sqrt(2)*sg0*np.maximum(D,1e-30)/Dnow)); F=np.maximum.accumulate(F)
            dF=np.gradient(F,t) if len(t)>2 else np.zeros_like(t)
            sfr=np.interp(t-delay,t,dF,left=0)
            if region=='comoving': r=np.ones_like(t)
            elif region=='diamond':
                eta_end=eta[-1] if s<0 else eta[-1]+1/(a[-1]*H0*math.sqrt(s*OL))
                if s<0: eta_end=sol.y[4,-1]
                r=np.minimum(eta,eta_end-eta)
            else:  # Hubble sphere, intersected with the causal past
                r=np.minimum(1/(a*np.maximum(np.abs(H),1e-12)),eta)
            rate=sfr*r**3; Wtot=np.trapezoid(rate,t)*s_abs     # flat prior: dP ~ d s = |s| dln|s|
            rows.append((s,Wtot,OLz,rate*s_abs,t))
    return rows
out={}
for region in ('comoving','diamond','hubble'):
    rows=weights(region)
    lns=np.log(np.logspace(-2.5,2.5,160)); dl=lns[1]-lns[0]
    Wp=sum(r[1] for r in rows if r[0]>0)*dl; Wm=sum(r[1] for r in rows if r[0]<0)*dl
    Wpos=[r[1] for r in rows if r[0]>0]; cdf=np.cumsum(Wpos)/np.sum(Wpos)
    P_lt1_pos=float(np.interp(0,lns,cdf))
    # distribution of Omega_L seen, over both signs
    OLall=np.concatenate([r[2] for r in rows]); Wt=np.concatenate([r[3]*np.gradient(r[4]) for r in rows])
    o=np.argsort(OLall); c=np.cumsum(Wt[o]); c/=c[-1]
    Pneg=float(np.interp(0,OLall[o],c)); P069=float(np.interp(0.69,OLall[o],c))
    out[region]=dict(frac_negative_Lambda=Wm/(Wm+Wp),P_Lambda_lt_obs_given_pos=P_lt1_pos,P_OmL_seen_lt0=Pneg,P_OmL_seen_lt069=P069)
    print('%-9s: observers in Lambda<0 universes = %.2f ; P(Omega_L seen < 0) = %.2f ; P(Omega_L seen < 0.69) = %.2f ; P(rhoL<obs | Lambda>0) = %.2f'%(region,Wm/(Wm+Wp),Pneg,P069,P_lt1_pos))
json.dump(out,open(HERE+'b3_ch5_negative_lambda.json','w'),indent=1)
ok(abs(out['hubble']['P_Lambda_lt_obs_given_pos']-0.55)<0.1,'Lambda>0 branch reproduces the ln-a computation for the Hubble sphere (0.55)')
