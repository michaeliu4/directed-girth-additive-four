"""Exact scalar certificates for capped-flat continuous dual allowances.
Graph interfaces are supplied externally; this does not establish their hypotheses.
Python standard library; all decisions use Fraction, no floating-point logs.
"""
from fractions import Fraction as Q
from pathlib import Path
import json

EPS=Q(1,100000)

def log_bounds(x, terms=32):
    """Enclose log(1+x), x>=0, by the positive atanh series."""
    assert x>=0
    v=x/(2+x)
    lo=2*sum(v**(2*k+1)/Q(2*k+1) for k in range(terms))
    hi=lo+2*v**(2*terms+1)/((2*terms+1)*(1-v*v))
    return lo,hi

def verify(data,verbose=True,results=None):
    T,A,C,m,F,cap=map(Q,data['parameters'])
    assert Q(data['exception_charge']) == Q(1619,1000)
    assert T>2*m and m>=0 and T>0 and C>1
    K=C-1; phi=1+K/T; tau=1-m/T
    assert (2*K-1)*T>2*K*m+K
    # Generic frontier cut with half-root allowance; independent of rank policy.
    far=min((1+Q(1,s))*(Q(1,2)+(s+F/T)/(K+F))+
            ((1+Q(1,s))*(A+Q(1,2))-C)/T for s in range(2,13))
    assert far<1,('far',float(far))
    if m!=A-C:
        # The stated global drift cap is an EXTERNAL PREMISE for m=1.
        # Defaults to 175 for the older A15 certificates; A6 may supply 118.
        assert C==4 and m==1 and T+C>=Q(data.get('drift_cap','175'))
    margins=[]; clocks=[]
    rects=[]
    for row in data['rows']:
        L,U,b0,b1=map(Q,row['rectangle']);rects.append((L,U,b0,b1))
        z,e,frac=map(Q,row['policy']);sd=row['sd']
        qb=1+max(0,-b0)/T;ql=1-max(0,b1)/T;P=1+(U+b1)/T
        charge=Q(1619,1000)
        assert charge*charge-charge-1>0 and charge>1
        bad=charge*e;f=z-bad;a=ql*(1-f)
        X=tau*(K+L);Y=tau*(K+e*T+(1-e)*b0)
        assert 0<bad<z<=1 and 0<e<1 and ql>0 and P>=1 and X>qb and Y>0
        credit=(ql+Q(1,2)*(1-U/T))/phi
        ld=1+Q(1,sd);Ad=Q(5) if cap and ld*cap/T<1-Q(1,100000) else A
        assert (Ad-credit)*ld-C>=0, 'no-gate offset must decrease along the ray'
        E=(1-((Ad-credit)*ld-C)/T)/ld-Q(1,2)
        D=min(Q(998,1000),E*(T+2*K)/(sd+P+(T+K)*E)-Q(1,50000))
        assert 0<D<1 and D>a
        ds=ld*(Q(1,2)+(sd+P)*D/(T*(1-D)+K*(2-D)))+((Ad-credit)*ld-C)/T
        assert ds<1
        if Ad!=A:assert ld*cap/T<1
        beta=1-f+(D/qb-(1-f))*frac;b=beta*qb
        assert 0<=frac<=1 and 1-f<=beta<1 and b<=D
        av=[]
        for hi,pol in enumerate(row['allowances']):
            s=int(pol[0]);hc=Q(pol[1]);theta=Q(pol[2]);ell=1+Q(1,s)
            assert 2<=s<=13 and 0<hc<1 and 0<=theta<=1
            rho=qb/(X-qb);u0=bad+theta*f;sl=tau*rho/(1+rho*u0)
            miss=max(0,hc-(a if hi else 0)); assert miss<Y
            j0=3/T+tau*log_bounds(rho*u0)[1]-sl*u0+tau*log_bounds(miss/(Y-miss))[1]
            Jz=j0+sl*z; assert 0<j0<Jz<Q(1,3),('clock',float(Jz))
            clocks.append(Q(1,3)-Jz)
            Ai=Q(5) if cap and ell*cap/T+Jz<1-Q(1,100000) else A
            assert (Ai-credit)*ell-C>=0, 'repair offset must decrease along the ray'
            H=1-ell/2-((Ai-credit)*ell-C)/T
            aa=T+2*K;bb=T+K;B=ell*(s+P-1);dd=ell*phi*(b if hi else 0)
            den=lambda u:bb*(H-j0-sl*u)+B
            inv=lambda u:(aa*(H-j0-sl*u)-dd)/den(u)-EPS
            assert H-j0-sl*z>0 and den(z)>0 and inv(z)>0
            # min(hc,inv) is continuous and nonincreasing. The untruncated inverse
            # has negative derivative since dd*bb+aa*B>0.
            assert dd*bb+aa*B>0 and aa-bb*(hc+EPS)>0
            split=(H-j0-((hc+EPS)*B+dd)/(aa-bb*(hc+EPS)))/sl
            split=max(0,min(z,split))
            lower=Q(0);left=bad
            if split>left:
                lower+=(split-left)*hc;left=split
            if left<z:
                con=dd+aa*B/bb
                logr=log_bounds((den(left)-den(z))/den(z))[1]
                lower+=(aa/bb-EPS)*(z-left)-con/(bb*sl)*logr
            assert lower>0
            av.append(lower/f)
            if Ai!=A:assert ell*cap/T+Jz<1
            # Whole-prefix pointwise repair follows from inversion and EPS.
            for u in (Q(0),split,z):
                h=min(hc,inv(u))
                assert 0<h<1 and max(0,h-(a if hi else 0))<=miss
                sc=ell*(Q(1,2)+((s+P-1)*h+phi*(b if hi else 0))/(T*(1-h)+K*(2-h)))+((Ai-credit)*ell-C)/T+j0+sl*u
                assert sc<1
        Blog=log_bounds(f/(1-beta)-1)[0]
        Bdual=1+beta*beta/(2*(1-beta))+1-f+f*Blog-beta*f/(1-beta)
        V=D*D/(2*(1-beta))
        const=av[0]+(f/(1-beta)-1)*av[1]-D*beta/(1-beta)
        assert f/(1-beta)-1>=0
        # V/q+Bq is convex. Its tangent at ql lower-bounds it for actual q.
        lb=V/ql+Bdual*ql+const+min(0,(qb-ql)*(Bdual-V/(ql*ql)))
        gap=lb-2-U/T
        margins.append(gap)
        if verbose: print('row',len(margins),'gap >',int(gap*10**9),'/10^9','positive',gap>0)
    # Cover 0<=R<=F, -R<=b<=F (may use deliberately enlarged b rectangles).
    levels=sorted(set([Q(0),F]+[x for r in rects for x in r[:2]]))
    for l,u in zip(levels,levels[1:]):
        if l>=F:continue
        spans=sorted((b,B) for L,U,b,B in rects if L<=l and U>=u)
        assert spans and spans[0][0]<=-u and spans[-1][1]>=F
        assert all(b<=a for (_,a),(b,_) in zip(spans,spans[1:]))
    if verbose:
        print('T,A,C,m,F,cap=',tuple(map(str,(T,A,C,m,F,cap))))
        print('least gap',float(min(margins)),'far margin',float(1-far),'clock margin',float(min(clocks)))
    if results is not None:
        # Reporting only: expose exact computed values for the standalone replay.
        results.update(incidence_margins=margins, clock_slacks=clocks, far_margin=1-far)
    return min(margins)>0

if __name__=='__main__':
    import sys
    args=sys.argv[1:] or ['certificate160.json','certificate-four224.json','certificate222.json']
    for arg in args:
        p=Path(arg)
        if not p.exists():p=Path(__file__).parent/arg
        print(p.name)
        assert verify(json.loads(p.read_text())), 'nonpositive incidence margin'
        print('PASS exact scalar certificate; graph/ray interfaces remain explicit premises')
