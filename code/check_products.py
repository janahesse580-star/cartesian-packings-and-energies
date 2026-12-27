"""Integer and rational checks for Cartesian packing and radial powers.
Python standard library, no network. Run with assertions enabled.
"""
from fractions import Fraction as Q
from math import prod
from itertools import product
if not __debug__:
    raise RuntimeError("Assertions must be enabled")

# Range reduction and a geometric bound on the tail of log.
def ln(x):
    assert x>=1
    y=(x-1)/(x+1)
    assert y<Q(2,3)
    n=64
    lo=2*sum(y**i/i for i in range(1,2*n,2))
    return lo,lo+2*y**(2*n+1)/((2*n+1)*(1-y*y))
def angle(x):
    s=sum((-1)**j*x**(2*j+1)/(2*j+1) for j in range(20))
    return s,s+x**41/41
a,b=angle(Q(1,5))
u,v=angle(Q(1,239))
pl=Q("3.14159265358979323846264")
ph=pl+Q(1,10**23)
assert pl<16*a-4*v<16*b-4*u<ph
# The cap/translation constants in dimensions 2 and 3 and the geometric
# upper bound for the remaining dimensions.
a=Q(1,36)
y=17*a/25
assert Q(32,15)/pl<Q(17,25)
assert Q(4*3*8,8*6**2)==Q(1,3)
assert Q(4**4,2*6**3)<Q(17,25) and Q(4,6)<1
c=a/2*(1-a/2)-y/2*(1+y/(2*(1-y)))
assert c==Q(476129,114436800)>Q(1,256)
print("Certified coefficient",c)
# Verify the smoothing geometry even when one normalized radius is zero.
count=0
for n,i,j,t in product([3,4,5,6,11,101,1000],range(13),range(13),[Q(1,2),Q(2,3),Q(1)]):
    x,z=Q(i,12),Q(j,12)
    h=x*z-t/n
    assert 1-h*h>=Q(1,2*n)
    dis=x*x+z*z-2*x*z*h
    assert dis==1-h*h+(h-x*z)**2-(1-x*x)*(1-z*z)
    assert max(dis,Q(1,n*n))<=(1+Q(2,n))*(1-h*h)
    count+=1
print("Rational angular checks",count)
# In a finite product group take an arbitrary packing of intervals and
# thicken them by one. Use counting measure for volume. Compute the
# normalized pair measure and its shifts without assuming independence.
def cyclic(N,x):
    return tuple(t%N for t in x)
def finite(N,d,centres):
    g=list(product(range(N),repeat=d))
    assert all(max(min((u-v)%N,(v-u)%N) for u,v in zip(x,z))>=2
               for x in centres for z in centres if x!=z)
    M={x:0 for x in g}
    for x,z in product(centres,repeat=2):
        M[cyclic(N,[u-v for u,v in zip(x,z)])]+=1
    def K(y):return prod(max(0,3-min(t%N,(-t)%N)) for t in y)
    Z=sum(v*K(x) for x,v in M.items())
    assert N**d*Z>=len(centres)**2*9**d
    for y in g:
        assert sum(v*K([u-w for u,w in zip(x,y)]) for x,v in M.items() if v)<=Z
    bad=sum(v*K(x)*sum(min(t,N-t)>=2 for t in x) for x,v in M.items())
    assert Z-bad<=len(centres)*3**d
    return len(g)
val=0
for n,d in [(7,2),(8,2),(7,3)]:
    for j in range(1,4):
        U=list(product(range(n),repeat=d))
        U.sort(key=lambda x:sum((i+j)**2*t for i,t in enumerate(x))%(j+5))
        C=[]
        for x in U:
            if all(max(min((a-b)%n,(b-a)%n) for a,b in zip(x,z))>=2 for z in C):
                C.append(x)
        val+=finite(n,d,C)
print("Exact finite translation inequalities",val)
czl,czh=(1-ln(ph/2)[1])/2,(1-ln(pl/2)[0])/2
def delta(x):
    a,b=ln(1+1/(2*x))
    return x*a-czh,x*b-czl
assert delta(Q("0.2489732836"))[1]<0<delta(Q("0.2489732837"))[0]
print("Certified threshold interval (0.2489732836, 0.2489732837)")
for x,rate in zip(("1/4","0.26","0.28","0.30","1/3","0.40","0.49"),
                  ("0.00022221","0.0024314","0.007075","0.0119817","0.0206475","0.0393832","0.0667263")):
    w=Q(x)
    p,q=delta(w)
    r=2*w*p-ph**2*(1+2*w)*q**3/3
    assert r>Q(rate)
    print("lambda",x,"strict sufficient rate",rate,"lower bound x 10^18 (floor)",r*10**18//1)
# Critical-point cancellation for the independent polynomial construction.
for i in range(1,201):
    delta=Q(1,32*i)
    l=Q(1,2)-delta
    w=1/(1+2*l)
    t=2*delta
    L=2*w/(1-t)
    b=L*(1+t)/2
    g=2*t*t/(1-t*t)
    assert b>w and w<1<L
    d=lambda x:l/(1-x)-Q(1,2)/(L-x)-g/(b-x)
    assert d(0)>0 and d(w)==0
    assert 1-2/L<-2*t/(1+t*t)<-t
assert 1-Q(30,32)-Q(8,32**3)>0
print("Polynomial angular model checks",200)
print("Checks passed")
