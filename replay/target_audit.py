"""Standalone cross-check of the four target constants. Requires python-flint.
No modular-symbol table, PARI, SAC, or Mahler coefficients.
"""
from flint import arb, ctx
from math import gcd, prod, isqrt
from fractions import Fraction

if not __debug__:
    raise RuntimeError("Do not disable assertions")
ctx.prec=185

def primes_of(n):
    ans=[]
    for p in range(2,isqrt(n)+1):
        if n%p==0:
            ans.append(p)
            while n%p==0:
                n//=p
    if n>1: ans.append(n)
    return ans

def counts(k,J):
    # Prime traces via the character sum on V^2 = X(X^2+(k^2-8)X+16).
    # Build the composite coefficients by a direct product over prime powers.
    a=[0,1]
    for n in range(2,J+1):
        ps=primes_of(n)
        if n==2:
            tr=2-sum((w*w+z*w-z**3-((k*k-9)//4)*z*z-z)%2==0
                     for w in range(2) for z in range(2))
            assert tr==-1
        elif ps==[n]:
            residues=[-1]*n
            for y in range(n):
                residues[(y*y)%n]+=1
            tr=-sum(residues[(x*(x*x+(k*k-8)*x+16))%n] for x in range(n))
        else:
            tr=1
            for p in ps:
                e=n
                v,w=1,0
                while e%p==0:
                    v,w=a[p]*v-(p*w if k*(k*k-16)%p else 0),v
                    e//=p
                tr*=v
        a.append(tr)
    return a

def audit(k,t0,d0,k0):
    ps=primes_of(k*(k*k-16))
    N=prod(ps)
    split=[p for p in ps if p%4==1 or k%p==0]
    assert len(split)%2==1 and t0 in ps
    alpha={2,t0}
    beta=alpha.symmetric_difference(split)
    assert len(beta)>=3 and len(beta)%2
    A=prod(1+(-p if p in alpha else p) for p in [2]+ps)
    B=-prod(1+(-p if p in beta else p) for p in [2]+ps)
    a,b=A//gcd(A,B), B//gcd(A,B)
    assert min(a,b)>0
    # The Fricke split is skew to the two equal halves in one_auxiliary.py.
    pi=arb.pi()
    J=isqrt(64*N)+1
    an=counts(k,J)
    assert all(an[p]==(1 if p in split else -1) for p in ps)
    # Two exact Euler identities through order 10 at all primes <= J.
    for p in range(2,J+1):
        if primes_of(p)!=[p]:continue
        # (1-aX+cX^2)(1-paX+p^2cX^2) times diagonal product series
        v=an[p]
        c=0 if p in ps else p
        D=[1,-v*(1+p), c*(1+p*p)+p*v*v,-v*c*p*(p+1), c*c*p*p]
        signs=[1,-1][p in beta] if 2*N%p==0 else 0
        diagonal=[]
        v0,v1=1,0
        for j in range(11):
            diagonal.append((v0+(p*v1 if p==2 else 0)) *
                            (sum(p**i for i in range(j+1))+signs*p*sum(p**i for i in range(j))))
            v0,v1=v*v0-c*v1,v0
        numerator=[sum(D[i]*diagonal[j-i] for i in range(min(j,4)+1)) for j in range(11)]
        if p==2: expected=[1,2-2*v,8-4*v,16]
        elif p in ps: expected=[1,p*v*signs]
        else: expected=[1,0,-p*p]
        assert numerator==expected+[0]*(11-len(expected))
    L=arb(0)
    for q in [(-2*pi/arb(2*N).sqrt()).exp(),
              (-2*pi*(arb(2)/N).sqrt()).exp()]:
        L+=sum(an[i]*q**i/i for i in range(1,J+1))+arb(0,(2*q**(J+1)/(1-q)).abs_upper())
    # Descending Landen once, then the binomial series for the real integral.
    # Omega^+ = 4*pi/k * 2F1(1/2,1/2;1;1-16/k^2).
    m=1-arb(16)/(k*k)
    W,T=arb(0),arb(1)
    Q=3*k*k
    for i in range(Q):
        W+=T
        T*=m*(2*i+1)**2/(2*i+2)**2
    Omega=4*pi/k*(W+arb(0,(T/(1-m)).abs_upper()))
    x=L/Omega
    assert x>0 and x.rad()<arb("1e-10")
    assert x.contains(arb(int(d0*4))/4)
    # Distinct fractions with denominators at most 652 differ by at least 652^(-2).
    assert 2*x.rad()*652**2<1
    H0=2**(len(ps)+1)*576*d0
    assert H0==k0
    print(k,N,'t0',t0,'A,B',A,B,'a,b',a,b,'J',J,'Q',Q,'L1/Omega',x.str(15),
          'H/c',H0,flush=True)
if __name__=='__main__':
    for args in ((23,3,Fraction(1,4),2304),(27,23,Fraction(3,4),6912),
                 (35,3,Fraction(2),73728),(41,3,Fraction(2),36864)):
        audit(*args)
    print('PASS: asymmetric Fricke split, binomial period, Euler coefficients through degree 10.')
