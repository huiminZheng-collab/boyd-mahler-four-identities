"""Exact finite checks for the residual certificates. Python 3.9+, standard library.

Run python -B four_cups.py. No input files. The algebraic and cohomological
arguments explaining these checks are in the paper.
"""
from itertools import product, permutations
from collections import Counter
from math import gcd, isqrt, prod

if not __debug__:
    raise RuntimeError('Run without -O')

# k, p, d^2, omega, P=((s0,s1),(y0,y1)), split Q or None, (a,b),
# expected R, order, value of (order/3)R.
CASES = [
 (23,31,3,5,((1,2),(28,22)),None,(11,-5),(10,8),24,(14,5)),
 (27,157,2,12,((9,10),(46,16)),None,(30,-1),(105,140),144,(25,108)),
 (35,61,2,13,((15,0),(33,0)),((39,0),(29,0)),(35,-1),(48,57),72,(16,31)),
 (41,109,2,45,((27,10),(76,72)),None,(36,64),(7,30),120,(26,84))]

def prime(n):
    return n >= 2 and all(n%i for i in range(2,isqrt(n)+1))

def finite(k,p,D,w,P,Q,ab,r,M,mult):
    a,b = ab
    disc = k*k*(k*k-16)
    assert prime(p) and p%3==1 and disc%p
    assert pow(D,(p-1)//2,p)==p-1 and (w*w+w+1)%p==0 and b%p
    zero,one = (0,0),(1,0)
    def const(n): return (n%p,0)
    def neg(z): return (-z[0]%p,-z[1]%p)
    def add(*xs): return tuple(sum(col)%p for col in zip(*xs))
    def mul(*xs):
        r,s = one
        for x,y in xs:
            r,s = (r*x+D*s*y)%p,(r*y+s*x)%p
        return r,s
    def power(z,n):
        if n<0:
            assert z!=zero
            n %= p*p-1
        out = one
        while n:
            if n%2: out = mul(out,z)
            n //= 2
            z = mul(z,z)
        return out
    def tr(z): return add(z,power(z,-1))
    def A(z): return add(const(a),mul(const(b),z))
    if Q is None:
        Q = tuple(power(z,p) for z in P)
    assert P!=Q
    v1,v2 = [],[]
    for s,y in (P,Q):
        assert add(tr(power(s,3)),tr(y),const(k))==zero and power(y,2)!=one
        v1.append(tr(s))
        v2.append(tr(mul(const(w),s)))
        assert A(v1[-1])==neg(power(y,-1)) and A(v2[-1])==neg(y)
    assert len(set(v1+v2))==4
    assert all(mul(v,v)!=const(4) for v in v1+v2)
    # Compute all coefficients of the two monic quadratics, then their product.
    def factor(v):
        h,j = mul(*v),neg(add(*v))
        assert h[1]==j[1]==0
        return [h[0],j[0],1]
    B,C = factor(v1),factor(v2)
    coeff = [0]*5
    for i,x in enumerate(B):
        for j,y in enumerate(C):
            coeff[i+j] -= b*x*y
    exact = [a*a-k*a+1,2*a*b+3*a-k*b,b*b+3*b,-a,-b]
    assert all((x-y)%p==0 for x,y in zip(coeff,exact))
    # Evaluate the norm on every base-field fibre above a cube where defined.
    checks=0
    for s in range(1,p):
        vs = [(t+pow(t,-1,p))%p for t in [(s*w**i)%p for i in range(3)]]
        fs = [(v*v+v*B[1]+B[0])%p for v in vs]
        if not all(fs): continue
        x=s**3%p
        for y in range(1,p):
            if (x+pow(x,-1,p)+y+pow(y,-1,p)+k)%p: continue
            assert (prod(y+a+b*v for v in vs)-y*prod(fs))%p==0
            checks+=1
    assert checks
    # Trace the divisor in the original coordinates.
    gamma = const(k*k-8)
    def phi(x,y):
        X = mul(const(-4),x,y)
        Y = mul(const(4),add(x,neg(y)),add(one,mul(x,y)))
        assert mul(Y,Y)==mul(X,add(mul(X,X),mul(gamma,X),const(16)))
        return X,Y
    def plus(U,V):
        if U is None: return V
        if V is None: return U
        x,y=U
        u,v=V
        if x==u:
            if add(y,v)==zero: return None
            m = mul(add(mul(const(3),x,x),mul(const(2),gamma,x),const(16)),power(add(y,y),-1))
        else:
            m = mul(add(y,neg(v)),power(add(x,neg(u)),-1))
        z = add(mul(m,m),neg(add(x,u,gamma)))
        return z,neg(add(y,mul(m,add(z,neg(x)))))
    def times(T,n):
        U=None
        for e in bin(n)[2:]:
            U=plus(U,U)
            if e=='1': U=plus(U,T)
        return U
    R=None
    for s,y in (P,Q):
        R = plus(R,phi(power(s,3),y))
        x0,y0=phi(power(s,-3),y)
        R = plus(R,(x0,neg(y0)))
    assert R==tuple(map(const,r))
    # Count on the minimal equation, transport to the cubic and enumerate triples.
    points=[None]+[(const(4*x),const(4*(2*y+x))) for x,y in product(range(p),repeat=2)
                   if (y*y+x*y-x**3-((k*k-9)//4)*x*x-x)%p==0]
    assert len(set(points))==len(points)==M and M%3==0
    assert R in points and R not in {times(T,3) for T in points}
    assert times(R,M//3)==tuple(map(const,mult))
    # Good Frobenius checks for odd torsion and a multiplicative prime of valuation one.
    q0=k-4
    assert prime(q0) and q0>3 and disc%q0==0 and disc%(q0*q0)
    assert ((k*k-8)**2-48)%q0
    det=[]
    for q,aq in [(2,-1),((5,-2) if k<35 else (19,4))]:
        assert disc%q and q-sum((y*y+x*y-x**3-((k*k-9)//4)*x*x-x)%q==0
                       for x,y in product(range(q),repeat=2))==aq
        det.append(1-q*aq+q**3)
    assert det[0]==11 and gcd(*det)==1 and (1-8)%3==2
    assert k*(k+4)%8==5
    print('k,p',k,p,'quadratics (ascending)',B,C,'norm checks',checks,
          'R',r,'M',M,'M/3 R',mult,'Frob determinants',det)

def obs():
    # Joint finite image conditional on the translation argument.
    rows = Counter((1,i,j,a,b) for a,b,c,d,i,j in product(range(3),repeat=6)
                   if (a*d-b*c)%3)
    assert len(rows)==72 and set(rows.values())=={6}
    mat=[(1,0,0,1,0),(1,1,0,1,0),(1,0,1,1,0),(1,0,0,2,0),(1,0,0,0,1)]
    assert all(row in rows for row in mat)
    det=sum((-1)**sum(pi[i]>pi[j] for j in range(5) for i in range(j))
            *prod(row[j] for row,j in zip(mat,pi)) for pi in permutations(range(5)))
    assert det==1
    print('row count',len(rows),'multiplicity',6,'five-row determinant',det)

for case in CASES:
    finite(*case)
obs()
print('PASS: finite checks only.')
