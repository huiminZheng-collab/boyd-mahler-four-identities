"""Check the curve-dependent bounds and integer gaps in Sections 6 and 7.
There is no implementation of a synthetic section space in this script.
"""
from fractions import Fraction as Q
from flint import arb,ctx
if not __debug__: raise RuntimeError("enable assertions")
ctx.dps=85
for k,N,H0,d,places,high,low,ndig in [
    (23,1311,2304,6,8600,5338938,2491,8526),
    (27,2139,6912,12,8600,8710898,2491,8527),
    (35,42315,73728,224,8560,21440672,19838,8529),
    (41,22755,36864,112,8560,11529777,19838,8528)]:
    delta=k*(k+4)
    assert delta%8==5 and 16*delta<172**2
    assert 8*arb(k+4).log()/(k+3)>arb("0.68")
    assert 8*arb(k-1).log()/(k-2)<arb("1.18")
    for a in (k-2,k+2):
        assert 1-Q(a,20)+Q(1,400)<0
        assert 20<a-Q(1,10) and a<44
    assert 2*arb.pi()/44/arb('1.18')>arb(1)/64
    assert 2*arb.pi()/20/arb('0.68')<64
    assert Q(118,100)*(k+4)/2<27
    assert Q(3,8)**2/Q(5,8)==Q(9,40)
    assert Q(5,8)*(k-Q(9,40))>2
    assert Q(3,8)<2*Q(68,100)
    x=Q(11,8)
    y=x*x+(k+2)*x+1
    assert Q(118,100)*y<256
    assert Q(118,100)**2*(2*x+k+2)*y<2**20
    assert 10**(ndig-1) <= 2**28300*163*H0*d < 10**ndig
    C=8 if k in (23,27) else 1
    assert high==1+59*N*C*(places+28)//1000
    assert low==231*(places+28)//(100*C)
    b=4*arb.pi()**2/(N*C)
    r=arb(16)/(k*k)
    tail_mu = r**(places+2)/(2*(places+2)*(1-r))
    tail_hi = N/(2*arb.pi()**2)*(b+arb(1)/(high+1))*(-b*(high+1)).exp()/(1-(-b).exp())
    tail_lo = 2*arb(-C*(low+1)).exp()/(C*(1-arb(-C).exp()))
    rounded = arb(N)/(4*arb.pi()**2)*9*high/10**(places+28)
    assert 10**(places+12)*(rounded+tail_mu+tail_hi+tail_lo)<1
    print("k", k, "integral test slack",places-ndig,"digits; component tails and block rounding checked")
assert 2*(973-1)==4*729*2//3
assert 3**72<2**115
assert arb(308).log()<6
assert 67**5<16**5*2**11
for u in [16,17,18,20,64]:
    t=2**u
    floor=max(Q(28300),Q(2**(u-1)-3,2))
    gap=floor-8-6*(2920+112*u)-12
    assert gap>0 and 2**(u-2)>672
    assert floor-3>2920+112*u+1
    assert Q(23,t)+54<55 and 2*(5+2**220)<2**250
    assert Q(202,20000)+Q(1,2)<1 and 2*201<20000
    assert 3072+290*t<t*t and 2*6*14**2*122<t**4
    assert 4*(1460+14*u)*7*56+4*49<2**26*u
    assert Q(5390,2**250)+Q(343,t*t)+Q(2**26*u,t**3)<1
    print("u",u,"gap at least",gap,"bits")
print('PASS. Bounds and constants only. The real balls and the section hypotheses are separate inputs.')
