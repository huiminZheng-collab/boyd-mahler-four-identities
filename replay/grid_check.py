"""Independent short check. No GP, no project modules, no rounded power tables.
The L-side uses the positive Fricke sign and the same Mellin identity as the long runs.
"""
from math import prod, isqrt
from flint import arb, ctx

if not __debug__:
    raise RuntimeError('Assertions required')

ctx.dps = 178
cases = ((23,1311,6,2304), (27,2139,12,6912), (35,42315,224,73728), (41,22755,112,36864))
pi = arb.pi()
C = arb(1)/32
J = 9216
L = 160
Mmax = max((N+3)//4 for k,N,d,Hc in cases)
primes = []
for n in range(2,Mmax+1):
    if all(n%p for p in primes if p<=isqrt(n)):
        primes.append(n)
E1 = [None]+[(C*j).gamma_upper(0) for j in range(1,J+1)]
E1tail = 2*(-C*(J+1)).exp()/(C*(1-(-C).exp()))

def coeffs(k,N,M):
    # Euler factors from Legendre sums on the exact model, including odd bad primes.
    factors = [p for p in primes if k*(k*k-16)%p==0]
    assert prod(factors)==N
    a = [0]+[1]*M
    for p in primes:
        if p>M:
            break
        if p==2:
            tr = -1
        else:
            symbol = [-1]*p
            symbol[0] = 0
            for x in range(1,(p+1)//2):
                symbol[(x*x)%p]=1
            tr = -sum(symbol[(x*(x*x+(k*k-8)*x+16))%p] for x in range(p))
        if N%p==0:
            assert tr == (1 if k%p==0 or p%4==1 else -1)
        else:
            assert tr*tr<=4*p
        b,u,v = p,tr,1
        while b<=M:
            for cof in range(1,M//b+1):
                if cof%p:
                    a[b*cof] *= u
            b,u,v = b*p, tr*u-(p*v if N%p else 0),u
    assert prod(-a[p] for p in factors)==-1
    assert all(abs(x)<=2*i for i,x in enumerate(a))
    return a

def grid(k):
    # Product over the second L-th roots of unity by a Chebyshev recurrence.
    total = arb(0)
    for j in range(L):
        z = k+2*(2*pi*j/L).cos()
        a,b = arb(2),z
        for _ in range(1,L):
            a,b = b,z*b-a
        total += (b-2*(-1)**L).log()
    q = arb(4)/k
    return total/L**2 + arb(0,(2*q**L/(L*(1-q))).abs_upper())

def ell(k,N):
    M = (N+3)//4
    a = coeffs(k,N,max(M,J))
    b = 4*pi**2/(N*C)
    tail = N/(2*pi**2)*(b+arb(1)/(M+1))*(-b*(M+1)).exp()/(1-(-b).exp())
    first = sum(a[j]*(1+j*b)*(-j*b).exp()/j**2 for j in range(1,M+1))*N/(4*pi**2)
    second = sum(a[j]*E1[j] for j in range(1,J+1))
    return first+second+arb(0,(tail+E1tail).abs_upper())

for k,N,d,Hc in cases:
    mu,lp = grid(k),ell(k,N)
    assert mu>0 and lp>0
    r = lp/(d*mu)-1
    assert r.contains(0) and abs(r)*10**110<1
    places = 8600 if k<35 else 8560
    cap = 2**28300 * 163*Hc*d
    digits = next(i for i in range(8500,8550) if cap<10**i)
    assert 10**(digits-1)<=cap<10**digits
    assert digits<places
    print(k,N,d,'m',mu.str(22),'Lprime',lp.str(22),'relative',r.str(5),
          'cap_digits',digits,'long_slack',places-digits,flush=True)
print('PASS: 160 x 160 grid vs direct counts and upper gamma. No SAC inference in this test.')
