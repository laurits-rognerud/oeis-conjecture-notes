"""Verify Phuc's conjectured constants for Hanna's A101785 and A101786.
AI-assisted research by Laurits Rognerud. Unrefereed.
Requires Python 3, mpmath and sympy.
"""
from fractions import Fraction
from math import comb
import sympy as sp
import mpmath as mp

def gf_terms(t, limit):
    # From (A-1)(1-t*x^2*A^2)=x*A. Cache the square and cube.
    a, sq, cube = [1], [1], [1]
    for n in range(1, limit+1):
        a.append(a[n-1] + (t*(cube[n-2]-sq[n-2]) if n>=2 else 0))
        sq.append(sum(a[j]*a[n-j] for j in range(n+1)))
        cube.append(sum(sq[j]*a[n-j] for j in range(n+1)))
    return a

def explicit(t,n):
    if not n: return 1
    return sum(Fraction(comb(n-k-1,k)*comb(n,2*k)*t**k,2*k+1)
               for k in range((n-1)//2+1))

def rec_terms(t, seed, limit):
    # Both recurrences are credited to Vaclav Kotesovec in the OEIS entries.
    a=seed[:4]
    for n in range(4,limit+1):
        if t==1:
            numerator=(6*n*(182*n**3-849*n*n+1075*n-264)*a[-1]
                       -2*(182*n**4-1122*n**3+2011*n*n-603*n-648)*a[-2]
                       +6*(n-3)*(364*n**3-1698*n*n+2267*n-696)*a[-3]
                       -5*(n-4)*(n-3)*(91*n*n-197*n+72)*a[-4])
            denom=4*n*(n+1)*(91*n*n-379*n+360)
        else:
            numerator=(3*n*(62*n**3-285*n*n+359*n-88)*a[-1]
                       +(62*n**4-378*n**3+1009*n*n-1425*n+792)*a[-2]
                       +(n-3)*(682*n**3-3135*n*n+4133*n-1272)*a[-3]
                       -9*(n-4)*(n-3)*(31*n*n-65*n+24)*a[-4])
            denom=2*n*(n+1)*(31*n*n-127*n+120)
        val,rem=divmod(numerator,denom)
        assert rem==0,(n,t)
        a.append(val)
    return a

def check(t):
    u,Y=sp.symbols('u Y')
    h=1-t*u**2
    phi=1+u/h
    f=h**2-2*t*u**3
    d=phi/u
    c2=d**2*phi/(2*sp.diff(phi,u,2))
    H,B,Q=((-36*Y**3+2160*Y**2+1059*Y-2180,182**2,4*Y**4-12*Y**3+4*Y**2-24*Y+5) if t==1 else
           (-36*Y**3+6080*Y**2+3151*Y-12456,192200,2*Y**4-6*Y**3-2*Y**2-22*Y+9))
    assert sp.cancel(u*sp.diff(phi,u)-phi+f/h**2)==0
    assert sp.cancel(sp.diff(phi,u,2)-2*t*u*(3+t*u**2)/h**3)==0
    for identity in (Q.subs(Y,d),c2-H.subs(Y,d)/B):
        numer,denom=sp.fraction(sp.cancel(identity))
        assert sp.rem(numer,f,u)==0
        assert sp.gcd(denom,f,u)==1
    mp.mp.dps=85
    tau=mp.findroot(lambda z:(1-t*z*z)**2-2*t*z**3, (mp.mpf('0.4'),mp.mpf('0.62')))
    phi0=1+tau/(1-t*tau**2)
    rate=phi0/tau
    var=tau*tau*(2*t*tau*(3+t*tau**2)/(1-t*tau**2)**3)/phi0
    c=phi0/mp.sqrt(2*var)
    assert abs(sp.lambdify(Y,H/B,'mpmath')(rate)-c*c)<mp.mpf('1e-78')
    probs=[(1/phi0,0)]+[(tau*(t*tau*tau)**j/phi0,2*j+1) for j in range(400)]
    mass=sum(p for p,i in probs)
    mean=sum(p*i for p,i in probs)
    second=sum(p*(i-1)**2 for p,i in probs)
    assert max(abs(mass-1),abs(mean-1),abs(second-var))<mp.mpf('1e-78')
    a=gf_terms(t,90)
    long=rec_terms(t,a,10000)
    assert all(a[n]==explicit(t,n)==long[n] for n in range(len(a)))
    # Lagrange coefficient: compute coefficients of phi(z)^N by repeated convolution.
    coeff=[1]; base=[1]+[t**((k-1)//2) if k%2 else 0 for k in range(1,31)]
    for N in range(1,32):
        coeff=[sum(coeff[j]*base[k-j] for j in range(min(k,len(coeff)-1)+1)) for k in range(31)]
        assert coeff[N-1]==N*a[N-1]
    print('t =',t,' tau =',mp.nstr(tau,16),' d =',mp.nstr(rate,18),' c =',mp.nstr(c,18))
    errs=[]
    for n in [100,1000,10000]:
        r=long[n]*mp.sqrt(mp.pi)*mp.mpf(n)**mp.mpf('1.5')/rate**n
        print('n =',n,' normalized coefficient =',mp.nstr(r,16))
        errs.append(abs(r/c-1))
    assert errs[0]>errs[1]>errs[2] and errs[-1]<mp.mpf('0.0005')
def check_family():
    # Long division in Q(t)[u] yields a symbolic certificate for all t > 0.
    t,u,D=sp.symbols('t u D')
    h=1-t*u**2
    phi=1+u/h
    f=h**2-2*t*u**3
    d=phi/u
    Q=4*D**4-12*D**3+(12-8*t)*D**2-(20*t+4)*D+4*t**2+t
    P=(-36*D**3+(1024*t**2+848*t+288)*D**2
       +(512*t**2+556*t-9)*D-1024*t**3-976*t**2-180*t)
    B=4*t*(64*t+27)**2
    C=d**2*phi/(2*sp.diff(phi,u,2))
    denoms=[(u*h)**4, 4*t*u**3*(64*t+27)**2*h**3*(t*u**2+3)]
    for expr,denom in zip([Q.subs(D,d),C-P.subs(D,d)/B],denoms):
        poly=sp.cancel(expr*denom)
        assert sp.denom(poly)==1
        quotient,remainder=sp.div(poly,f,u,domain=sp.QQ.frac_field(t))
        assert remainder==0 and sp.cancel(quotient*f-poly)==0
    for w in [mp.mpf('0.25'),mp.mpf(7)/3,mp.mpf(10)]:
        mp.mp.dps=70
        lo,hi=mp.mpf(0),1/mp.sqrt(w)
        for _ in range(240):
            z=(lo+hi)/2
            if (1-w*z**2)**2-2*w*z**3>0:
                lo=z
            else:
                hi=z
        z=(lo+hi)/2
        rate=1/z+1/(1-w*z*z)
        cw=(1+z/(1-w*z*z))/mp.sqrt(2*z*z*(2*w*z*(3+w*z*z)/(1-w*z*z)**3)/(1+z/(1-w*z*z)))
        pred=sp.lambdify((t,D),P/B,'mpmath')(w,rate)
        assert abs(pred/cw**2-1)<mp.mpf('1e-60')
        assert abs(sp.lambdify((t,D),Q,'mpmath')(w,rate))<mp.mpf('1e-60')
    print('Parameterized quartic and constant polynomial: exact remainders 0, 0.')

check_family()
for t in [1,2]:
    check(t)
print('PASS')
