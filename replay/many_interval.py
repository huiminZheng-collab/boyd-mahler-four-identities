"""Shared code from extend_interval.py, different curves, split C=1. Long run: python -B many_interval.py 8560 5.
Compute just the initial coefficients before the E1 pool, then all ellan values sequentially.
Uses one long vector at a time. """
from extend_interval import Pool,vec,lowblock,walk,high,arb,ctx,time,sys
from math import gcd
models=[(41,22755,112),(35,42315,224)]
def run(d=8560,w=5):
    start=time.monotonic()
    def report(*args):print(round(time.monotonic()-start,2),*args,flush=True)
    D=d+28
    ctx.dps=d+70
    J=231*D//100
    a0=[vec(k,N,J) for k,N,r in models]
    terms=[(n,a0[0][n],a0[1][n]) for n in range(1,J+1) if a0[0][n] or a0[1][n]]
    report("E1 cutoff",J,"needed",len(terms),"digits",d,"split",1,"workers",w)
    partial=[]
    with Pool(w) as pool:
        # Spread the largest arguments across workers and use the same E1 value for both cases.
        pieces=[(d,1,terms[i:i+32]) for i in range(0,len(terms),32)]
        sums=pool.map_async(lowblock,pieces[::-1],1)
        hi=[]
        for i,(k,N,r) in enumerate(models):
            M=1+59*N*D//1000
            report("coefficients",k,N,M)
            a=vec(k,N,M)
            assert a[:J+1]==a0[i] and a[19]==4 and gcd(11,1-19*a[19]+19**3)==1
            report("coefficient table verified",k)
            hi.append(high(N,a,1,d))
            report("high",k,hi[-1].str(25))
            del a
        partial=sums.get()
    tail=2*arb(-J-1).exp()/(1-arb(-1).exp())
    for i,(k,N,r) in enumerate(models):
        lo=sum(arb(v[i]) for v in partial)+arb(0,tail.abs_upper())
        val=hi[i]+lo
        mu=walk(k,d)
        err=val/(r*mu)-1
        report("k",k,"mu",mu.str(54),"Lprime",val.str(54),"factor",r)
        report("relative error",err.str(12))
        assert mu>3 and val>0 and abs(err)*10**d<1
        assert 73728*163*224*2**28300<10**8529
        report("certified |Lprime/(%d*mu)-1| < 10^(-%d)"%(r,d))
    report("PASS. Enclosures only.")
if __name__=='__main__':run(*map(int,sys.argv[1:]))

