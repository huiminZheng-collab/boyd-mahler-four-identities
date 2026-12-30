"""Boyd k=23 and 27, joint rigorous enclosures. python -B extend_interval.py 8600 8 5
GP on PATH; python-flint. No SAC inputs. Each estimate is a strict inequality.
"""
from flint import arb,ctx,fmpz
from array import array
import ast,subprocess,shutil,sys,os,time,math
from multiprocessing import Pool
if not __debug__: raise RuntimeError("enable asserts")
models=[(23,1311,6),(27,2139,12)]
def vec(k,N,M):
    b=(k*k-9)//4
    program=('E=ellinit([1,%d,0,1,0]);print([ellglobalred(E)[1],ellrootno(E)])\n'
             'print(ellan(E,%d))\nquit\n'%(b,M))
    gp=shutil.which('gp') or shutil.which('gp.exe')
    assert gp
    p=subprocess.run([gp,'-q','-f','-s',str(max(50000000,85*M))],input=program,
         encoding='ascii',capture_output=True,creationflags=subprocess.CREATE_NO_WINDOW if os.name=='nt' else 0)
    assert not p.returncode and not p.stderr.strip() and '***' not in p.stdout,p.stderr[:500]
    head,rest=p.stdout.strip().split('\n',1)
    assert ast.literal_eval(head)==[N,1] and rest[0]=='[' and rest[-1]==']'
    a=array('i',[0])
    a.extend(map(int,rest[1:-1].split(',')))
    assert len(a)==M+1 and all(abs(v)<=2*n for n,v in enumerate(a))
    sieve=bytearray(b'\1')*(M+1)
    for t in range(2,M+1):
        if not sieve[t]:continue
        if t<=127:
            assert a[t]==t-sum((y*y+x*y-x*x*x-b*x*x-x)%t==0 for x in range(t) for y in range(t))
        for n in range(t+t,M+1,t):
            j=n//t
            sieve[n]=0
            assert a[n]==a[t]*a[j]-(t*a[j//t] if N%t and j%t==0 else 0)
    return a
def lowblock(arg):
    d,c,terms=arg
    ctx.dps=d+75+(c*terms[-1][0]*44)//100
    y=[arb(0),arb(0)]
    for n,a,b in terms:
        z=c*n
        # E1(z) = z 2F2(1,1;2,2;-z) - log z - EulerGamma.
        t=z*arb(-z).hypgeom([1,1],[2,2])-arb(z).log()-arb.const_euler()
        assert t.is_finite()
        y[0]+=a*t
        y[1]+=b*t
    return [x.str(d+45) for x in y]
def walk(k,d):
    val=arb(k).log(); t=arb(1)
    m=1+d
    for j in range(1,m+1):
        t=t*(4*j-2)**2/(k*k*j*j)
        val-=t/(2*j)
    r=arb(16)/(k*k)
    return val+arb(0,(r**(m+1)/(2*(m+1)*(1-r))).abs_upper())
def high(N,a,c,d):
    M=len(a)-1
    beta=4*arb.pi()**2/(N*c)
    assert beta*M>arb('2.31')*(d+22)
    q=(-beta).exp()
    # Rectangular splitting. Each table entry is within 2 of the exact scaled value.
    B=math.isqrt(M)+1
    unit=fmpz(10)**(d+28)
    def approx(t):
        r=t.mid().floor().unique_fmpz()
        assert r is not None and abs(t-r)<2
        return r
    tab=[]
    x=arb(unit)
    for j in range(1,B+1):
        x*=q
        tab.append((approx(x),approx(beta*x)))
    step=q**B
    v=arb(0)
    for l in reversed(range(0,M,B)):
        s=fmpz(0)
        for n in range(l+1,min(l+B,M)+1):
            if a[n]:
                t,u=tab[n-1-l]
                s+=((t+n*u)*a[n])//(n*n)
        v=v*step+s
    # For |a_n| <= 2n, error <1+2n*(2+2n)/n^2<=9 per term.
    v=(v+arb(0,9*M))/unit
    tail=2*(beta+arb(1)/(M+1))*q**(M+1)/(1-q)
    return N/(4*arb.pi()**2)*(v+arb(0,tail.abs_upper()))
def main(d=8600,c=8,w=5):
    start=time.monotonic()
    def report(*args):print(round(time.monotonic()-start,2),*args,flush=True)
    ctx.dps=d+70
    D=d+28
    J=231*D//(100*c)
    assert J>0 and d>=40
    aa=[]
    for k,N,r in models:
        M=1+59*N*c*D//1000
        report("coefficients",k,N,M)
        a=vec(k,N,M)
        aa.append(a)
    terms=[(n,aa[0][n],aa[1][n]) for n in range(1,J+1) if aa[0][n] or aa[1][n]]
    report("E1 cutoff, needed",J,len(terms),"digits",d,"split",c,"workers",w)
    with Pool(w) as workers:
        sums=workers.map_async(lowblock,[(d,c,terms[i:i+12]) for i in range(0,len(terms),12)],1)
        hi=[]
        for a,(k,N,r) in zip(aa,models):
            hi.append(high(N,a,c,d))
            report("high",k,hi[-1].str(25))
        partial=sums.get()
    tail=2*arb(-c*(J+1)).exp()/(c*(1-arb(-c).exp()))
    for i,(k,N,r) in enumerate(models):
        lo=sum(arb(v[i]) for v in partial)+arb(0,tail.abs_upper())
        val=hi[i]+lo
        mu=walk(k,d)
        err=val/(r*mu)-1
        report("k",k,"mu",mu.str(54),"Lprime",val.str(54),"factor",r)
        report("relative error",err.str(12))
        assert mu>3 and val>0 and abs(err)*10**d<1
        report("certified |Lprime/(%d*mu)-1| < 10^(-%d)"%(r,d))
    report("PASS. Enclosures only.")
if __name__=='__main__':main(*map(int,sys.argv[1:]))
