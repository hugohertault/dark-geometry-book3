# Dark Geometry, Book III, Chapter 5. (c) Hugo Hertault 2026, MIT License.
# Measures on Lambda counted in clock time, with observers weighted by the entropy produced
# (a) in the causal diamond of a clock worldline (Bousso-Harnik-Kribs-Perez 2007, causal entropic principle),
# (b) in the Hubble sphere, the diamond of the trace identity.
# Reuses the Press-Schechter machinery of continuum-lambda/lambda-quantique/observateurs.py (flat prior, Lambda>0).
import os as _os
HERE=_os.path.dirname(_os.path.abspath(__file__))+'/'
LIK=_os.environ.get('B3_LIKE',HERE+'likelihood')
import numpy as np, json, math
from scipy.integrate import quad, solve_ivp
from scipy.special import erfc
ok=lambda c,m: print(('PASS ' if c else 'FAIL ')+m)
h=0.6766; Om=0.31; OL=0.69; ob=0.049; s8=0.81; ns=0.965
H0=h*100/977.8   # 1/Gyr
def T_EH(k):
    om=Om*h*h; fb=ob/Om; theta=2.7255/2.7
    s=44.5*np.log(9.83/om)/np.sqrt(1+10*(ob*h*h)**0.75)
    ag=1-0.328*np.log(431*om)*fb+0.38*np.log(22.3*om)*fb**2
    ke=k*h; G=Om*h*(ag+(1-ag)/(1+(0.43*ke*s)**4))
    q=k*theta**2/G; L=np.log(2*np.e+1.8*q); C=14.2+731/(1+62.5*q)
    return L/(L+C*q*q)
def sig(R):
    f=lambda lk: (np.exp(lk))**(3+ns)*T_EH(np.exp(lk))**2*(3*(np.sin(np.exp(lk)*R)-np.exp(lk)*R*np.cos(np.exp(lk)*R))/(np.exp(lk)*R)**3)**2
    return np.sqrt(quad(f,np.log(1e-4),np.log(1e3),limit=400)[0])
norm=s8/sig(8.0); rhom=2.775e11*Om
def sigM(M): return norm*sig((3*M/(4*np.pi*rhom))**(1/3))
def history(s):
    lna=np.linspace(np.log(1e-3),np.log(1e4),60000)
    a=np.exp(lna); E2=Om*a**-3+s*OL; H=H0*np.sqrt(E2)
    def rhs(x,y):
        aa=np.exp(x); e2=Om*aa**-3+s*OL; om=Om*aa**-3/e2
        return [y[1],-(2-1.5*om)*y[1]+1.5*om*y[0]]
    D=solve_ivp(rhs,(lna[0],lna[-1]),[a[0],a[0]],t_eval=lna,rtol=1e-8,atol=1e-12).y[0]
    dl=np.diff(lna)
    t=np.concatenate([[0],np.cumsum(0.5*(1/H[1:]+1/H[:-1])*dl)])+2/(3*H[0])
    eta=np.concatenate([[0],np.cumsum(0.5*(1/(a[1:]*H[1:])+1/(a[:-1]*H[:-1]))*dl)])+2/(a[0]*H[0])
    return t,a,D,s*OL/E2,eta,1/(a*H)
t0,a0_,D0,_,_,_=history(1.0); Dnow=np.interp(13.8,t0,D0)
def trapweights(x):
    w=np.gradient(x)
    w[[0,-1]]*=.5
    return w
def run(weight,Mth=1e12,delay=3.0,dc=1.686):
    sg0=sigM(Mth); ss=np.logspace(-2.5,2.5,200); lns=np.log(ss)
    tgrid=np.linspace(0.05,400,8000)
    W=[]; OLs=[]; R=[]
    for s in ss:
        t,a,D,OLz,eta,rH=history(s)
        Dg=np.interp(tgrid,t,D); OLg=np.interp(tgrid,t,OLz); etag=np.interp(tgrid,t,eta); rHg=np.interp(tgrid,t,rH)
        F=erfc(dc/(np.sqrt(2)*sg0*Dg/Dnow)); dF=np.gradient(np.maximum.accumulate(F),tgrid)
        sfr=np.interp(tgrid-delay,tgrid,dF,left=0)          # entropy production per comoving volume ~ star formation, delayed
        if weight=='diamond':
            eta_end=eta[-1]+1/(a[-1]*H0*math.sqrt(s*OL)) # remaining conformal time to the future boundary (de Sitter tail)
            r=np.minimum(etag,eta_end-etag)
        elif weight=='hubble':
            r=rHg
        else:
            r=np.ones_like(tgrid)
        rate=sfr*r**3
        W.append(np.trapezoid(rate,tgrid)*s); OLs.append(OLg); R.append(rate*s)
    W=np.array(W); Wn=W/np.trapezoid(W,lns)
    cdf=np.concatenate([[0],np.cumsum(0.5*(Wn[1:]+Wn[:-1])*np.diff(lns))])
    Plt1=np.interp(0,lns,cdf); smed=np.exp(np.interp(0.5,cdf,lns))
    OLall=np.concatenate(OLs); Wt=np.concatenate([ri*trapweights(tgrid)*trapweights(lns)[i] for i,ri in enumerate(R)])
    o=np.argsort(OLall); c=np.cumsum(Wt[o]); c/=c[-1]
    return dict(weight=weight,Mth=Mth,delay=delay,P_s_lt_1=float(Plt1),s_median=float(smed),
                OmL_median=float(np.interp(0.5,c,OLall[o])),OmL_16_84=[float(x) for x in np.interp([0.16,0.84],c,OLall[o])],
                P_OmL_lt_069=float(np.interp(0.69,OLall[o],c)))
if __name__=='__main__':
    out=[]
    for weight in ('comoving','diamond','hubble'):
        for Mth in (1e11,1e12):
            r=run(weight,Mth); out.append(r)
            print('%-9s M>%.0e : P(rhoL<obs)=%.3f  s_med=%.2f  Omega_L observed median=%.2f [%.2f,%.2f]  P(Omega_L<0.69)=%.2f'%(weight,Mth,r['P_s_lt_1'],r['s_median'],r['OmL_median'],*r['OmL_16_84'],r['P_OmL_lt_069']))
    json.dump(out,open(HERE+'b3_ch5_diamond_measure.json','w'),indent=1)
    for dl in (0.0,5.0):
        r=run('hubble',1e12,delay=dl); out.append(r)
        print('hubble    M>1e12 delay=%.0f Gyr : P(rhoL<obs)=%.3f  s_med=%.2f  Omega_L median=%.2f  P(Omega_L<0.69)=%.2f'%(dl,r['P_s_lt_1'],r['s_median'],r['OmL_median'],r['P_OmL_lt_069']))
    json.dump(out,open(HERE+'b3_ch5_diamond_measure.json','w'),indent=1)
    typ=lambda P: 0.16<=P<=0.84
    for r in out:
        if r['weight']=='comoving': ok(not typ(r['P_OmL_lt_069']),'comoving count (Weinberg-type): Omega_L=0.69 atypical (P=%.2f)'%r['P_OmL_lt_069'])
        if r['weight']=='hubble': ok(typ(r['P_s_lt_1']) and typ(r['P_OmL_lt_069']),'instantaneous Hubble-sphere weighting: Lambda and Omega_L both typical (P=%.2f, %.2f)'%(r['P_s_lt_1'],r['P_OmL_lt_069']))
        if r['weight']=='diamond': ok(typ(r['P_s_lt_1']),'causal diamond: Lambda typical (P=%.2f); Omega_L at P=%.2f'%(r['P_s_lt_1'],r['P_OmL_lt_069']))
