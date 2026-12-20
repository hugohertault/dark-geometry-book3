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
sys.path.insert(0,HERE)
from b3_ch5_diamond_measure import sigM,Om,OL,H0,Dnow,trapweights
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
def weights(Mth=1e12,delay=3.0,dc=1.686):
    sg0=sigM(Mth)
    # The prior is uniform in s on two finite intervals. Reuse the same ODE for all regions.
    lns=np.linspace(-2.5,2.5,160)*np.log(10.)
    output={k:[] for k in ('comoving','diamond','hubble')}
    for sign in (1,-1):
        for x in np.exp(lns):
            s=sign*x
            # Matter + negative vacuum has t_crunch=2pi/(3H_Lambda).
            # Integrate to a0 on the returning branch even when it is later than 400 Gyr.
            tc=2*np.pi/(3*H0*np.sqrt(x*OL)) if s<0 else 0.
            sol=hist_t(s,max(400.,tc))
            assert sol.success
            if s<0:assert abs(sol.t[-1]-tc)<.01
            t=np.arange(.05, min(400.00001,sol.t[-1]),.05)
            if len(t)<3: raise ValueError('time grid')
            a,ad,D,Dd,eta=sol.sol(t); H=ad/a
            F=erfc(dc/(np.sqrt(2)*sg0*np.maximum(D,1e-30)/Dnow))
            sfr=np.interp(t-delay,t,np.gradient(np.maximum.accumulate(F),t),left=0)
            eta_end=sol.y[4,-1]
            if s>0: eta_end+=1/(sol.y[0,-1]*H0*math.sqrt(s*OL))
            # Endpoints on both sides are cut off at finite scale factor.
            radii=dict(comoving=1.,diamond=np.minimum(eta,np.maximum(eta_end-eta,0.)),
                       hubble=np.minimum(1/(a*np.maximum(np.abs(H),1.e-12)),eta))
            for region,r in radii.items():
                integral=trapweights(t)*sfr*r**3*x
                prob69=integral.sum() if s<0 else integral[(s*OL/(Om/a**3+s*OL))<.69].sum()
                output[region].append([integral.sum(),prob69])
    return output,lns
out={}
samples,lns=weights()
for region,values in samples.items():
    vals=np.array(values).reshape(2,len(lns),2)
    W=vals[:,:,0]@trapweights(lns)
    frac=float(W[1]/W.sum())
    wp=vals[0,:,0]
    cdf=np.r_[0.,np.cumsum((wp[1:]+wp[:-1])*np.diff(lns)/2)]/W[0]
    lt=float(np.interp(0.,lns,cdf))
    signed=float(frac+(1-frac)*lt)
    p69=float(np.sum(vals[:,:,1]@trapweights(lns))/W.sum())
    out[region]=dict(frac_negative_Lambda=frac,P_Lambda_lt_obs_given_pos=lt,P_OmL_seen_lt0=frac,
                     P_OmL_seen_lt069=p69,P_signed_Lambda_lt_obs=signed)
    print(region,out[region])
    ok(0<frac<signed<1 and 0<lt<1 and 0<p69<1,region+' fractions and signed percentile')
json.dump(out,open(HERE+'b3_ch5_negative_lambda.json','w'),indent=1)
ok(abs(out['hubble']['P_Lambda_lt_obs_given_pos']-0.55)<0.1,'positive branch close to the ln-a calculation, Hubble weighting')
