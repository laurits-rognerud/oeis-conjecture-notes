"""Exact checks and independent numerical enclosures for Bala's zeta(4) family.
Prepared for Laurits Rognerud with an OpenAI agent. Unrefereed.
"""
from fractions import Fraction as F
from math import comb, factorial, prod
import mpmath as mp

def central(m):
    A=F(-4,3)
    return A, A*sum(F(1,j*j) for j in range(1,m+1))

def residue(m,j):
    return F(4*(-1)**(m-j)*factorial(m)**2,3*j**3*factorial(m-j)*factorial(m+j))

def w(s):
    return 1+2*(-1)**s

def boxsum(m,j):
    return sum(F(w(r+j),r) for r in range(m-j+1,m+j+1))

def rational(m):
    A,B=central(m)
    return (A*sum(F(w(s),s**4) for s in range(1,m+1))
            +B*sum(F(w(s),s**2) for s in range(1,m+1))
            -sum(residue(m,j)*boxsum(m,j) for j in range(1,m+1)))

def floating(r):
    return mp.mpf(r.numerator)/r.denominator

def run():
    mp.mp.dps=130
    published=[F(1),F(35053,32400),F(2061943067,1905120000),
               F(18594731931460103,17180389306080000),
               F(257946156103293544441,238326360453941760000)]
    for n in range(16):
        m=2*n+1
        A,B=central(m)
        T=F(4*factorial(m)**2,3)
        for j in range(1,m+1):
            E=residue(m,j)
            exact=T/(2*j**5*prod(j*j-i*i for i in range(1,m+1) if i!=j))
            assert E==exact
            K=3*m+10
            v=sum(F(w(s),s-j)-F(w(s),s+j) for s in range(m+1,K+1))
            end=sum(F(w(r+j),r) for r in range(K-j+1,K+j+1))
            assert v+end==boxsum(m,j)
        for s in range(m+1,3*m+10):
            R=T/(s**4*prod(s*s-i*i for i in range(1,m+1)))
            k=s-m
            assert R==T/((k+m)**3*prod(range(k,k+2*m+1)))
            decomp=A/s**4+B/s**2+sum(residue(m,j)*(F(1,s-j)-F(1,s+j)) for j in range(1,m+1))
            assert decomp==R
        c=rational(m)
        if n<len(published): assert c==published[n]
        err=mp.zeta(4)-floating(c)
        lead=F(4,(m+1)**3*(2*m+1)*comb(2*m,m))
        assert abs(err/floating(lead)-1)<=mp.mpf(1)/(2*m)
        K=200
        partial=sum((1-2*(-1)**k)*T/((k+m)**3*prod(range(k,k+2*m+1))) for k in range(1,K+1))
        # Exact absolute tail bound from the factorial telescoping identity.
        bound=3*T/((K+1+m)**3*(2*m)*prod(range(K+1,K+1+2*m)))
        assert abs(err-floating(partial))<=floating(bound)+mp.mpf('1e-125')
        if n in (0,1,4,8,15):
            print('n =',n,'error =',mp.nstr(err,13),'error / first term =',mp.nstr(err/floating(lead),14))
    for p in (2,4):
        # Independent sums via residue classes modulo 2, not eta().
        val=(3*mp.zeta(p)-mp.zeta(p,mp.mpf(1)/2))/(2**p)
        target=(2**(2-p)-1)*mp.zeta(p)
        assert abs(val-target)<mp.mpf('1e-120')
    print('PASS: exact residue, pole, telescope, first five OEIS fractions; original series and error bound n=0..15')

if __name__=='__main__': run()
