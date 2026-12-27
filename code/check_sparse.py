"""Check rounding and the algebra of the list model on finite grids.
These are rational spot checks. No Euclidean densities are evaluated.
"""
from fractions import Fraction as F
from functools import lru_cache
from itertools import product
if not __debug__:
    raise RuntimeError("Assertions must be enabled")

# K at the starting dimension is J^3. At the penultimate and final
# dimensions allow arbitrary jumps from this value.
counts=[0,0]
for J in range(2,18):
    base=J**3
    for prev,K,L in product((1,2,3,11,37,1009),
                            (base,base+1,base**2+2),
                            (1,2,7)):
        x=prev*K
        Kx=K*L
        for N in sorted({x+i for i in range(17)} |
                        {j*x+d for j in (2,J-1,J,J+1,Kx//2,Kx)
                         for d in (-2,-1,0,1,2)}):
            if not x<=N<Kx*x:
                continue
            if N>=J*x:
                assert J<=N//x<=Kx and J*x<=N
                counts[0]+=1
            else:
                y=x//J
                assert prev<=y<=x and 2*y>=prev*J**2
                assert J<=N//y<=K and N<=2*J**2*y
                assert F(prev,y)+F(y,N)<=F(2,J)
                counts[1]+=1
print("One-step and two-step final choices",*counts)

# A rational varying scale satisfying the slope restrictions in the
# argument. Choose a simpler piecewise linear r with the same derivative
# and height bounds. Test the operations before gluing a prefix.
M=50
eta=F(1,1024)
rho=F(45,100)
def h(x):
    t=x.bit_length()-1
    return 1+F(t,4)+F(x-2**t,4*2**t)
def r(z):
    return F(8,100)*z+F(1,100)*abs(z-2)
@lru_cache(None)
def f(xs):
    A=sum(x for x in xs if x>=2)
    X=[max(0,x-M) for x in xs]
    return eta*A+rho*sum(X)+sum(x*r(h(M+x)) for x in X)/h(M+sum(X))

vals=(0,1,2,19,49,50,51,64,181)
cnt=0
for a,b,c,d in product(vals,repeat=4):
    ab,cd=(a,b),(c,d)
    both=ab+cd
    assert max(f(ab),f(cd))<=f(both)<=f(ab)+f(cd)
    assert f(both)<=f((a+b,c,d))
    cost=0
    for u,v in ((a,c),(b,d)):
        if min(u,v)>0:
            cost+=2*eta
            if u+v>M:
                cost+=F(67,100)*min(u,v)
    assert f((a+c,b+d))<=f(ab)+f(cd)+cost
    cnt+=1
print("Four-block tests with rational functions",cnt)
for n in vals[-3:]:
    x=n-M
    for k in range(1,26):
        u=f((n,))/n-f((n,)*k)/(k*n)
        assert u==F(x,n)*r(h(n))*(1/h(n)-1/h(M+k*x))
        assert 0<=u<=F(1,10)*(h(n*k)-h(n))/h(n)
print("Repeated-list checks",3*25)
print("Checks passed")
