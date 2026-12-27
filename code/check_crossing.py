"""Finite exact tests for the collision argument. Python standard library.
Costs in the first test are in units of log(2) at tilt one. These are
abstract independent laws and need not come from a periodic measure.
The second test uses actual grids and exact product comparisons.
"""
from fractions import Fraction as Q
from itertools import product
from math import prod
if not __debug__:
    raise RuntimeError("Assertions must be enabled")

runs=paths=landings=0
for ell in range(2,6):
    for rare in [Q(1,32768),Q(1,65536)]:
        for ordinary in [Q(1,3),Q(1,2),Q(2,3)]:
            for pos in range(ell):
                block={0:1-rare-ordinary,2:ordinary,32:rare}
                # With no pivot contribution and no exceptional value
                # the sum is strictly below the threshold.
                T=2*ell
                p=Q(1,2)/(1-rare)**(ell-1)
                pivot={0:p,T:1-p}
                dims=[2 if j==pos else 1 for j in range(ell)]
                laws=[pivot if j==pos else block for j in range(ell)]
                # The price q in the proof is log(Q0).
                Q0=7**(2*max(dims))*(8*ell)**2
                for d,law in zip(dims,laws):
                    assert sum(law.values())==1
                    assert sum(v*2**(z//2) for z,v in law.items())<=7**d
                    assert sum(v for z,v in law.items() if 2**z>Q0)<=Q(1,8*ell)
                outcomes=[(z,prod(l[s] for s,l in zip(z,laws)))
                          for z in product(*laws)]
                P=sum(w for z,w in outcomes if sum(z)<T)
                assert P==Q(1,2)
                assert sum(w for z,w in outcomes if sum(z)==T)>0
                # Integer products of masses avoid accumulating fractions
                # over the full set of paths.
                from math import lcm
                den=lcm(*(w.denominator for z,w in outcomes))
                raw=[(z,int(w*den)) for z,w in outcomes]
                per=[0]*ell
                reach=[0]*ell
                below=[(z,w) for z,w in raw if sum(z)<T]
                above=[(z,w) for z,w in raw if sum(z)>=T]
                for u,x in below:
                    for v,y in above:
                        paths+=1
                        val=sum(u)
                        for j in range(ell):
                            new=val-u[j]+v[j]
                            if val<T<=new:
                                per[j]+=x*y
                                if 2**v[j]<=Q0:
                                    assert Q0*2**val>=2**T
                                    reach[j]+=x*y
                                if new==T:
                                    landings+=1
                            val=new
                j=per.index(max(per))
                assert 4*ell*per[j]>=den**2
                assert 8*ell*reach[j]>=den**2
                mass=sum(w for z,w in below if Q0*2**sum(z)>=2**T)
                assert 8*ell*mass>=den
                unweighted=sum(w*2**sum(z) for z,w in below)
                assert 8*ell*Q0*unweighted>=den*2**T
                runs+=1
print("Independent laws",runs,"paths below to above or equal",paths)
print("Crossings landing exactly on the threshold",landings)
tests=0
for step in (Q(2,5),Q(1,2),Q(3,5),Q(4,5)):
    f=[1-(j*step)**2 for j in range(-4,5) if abs(j*step)<1]
    for k in range(1,6):
        pairs=[prod(v) for v in product(f,repeat=k)]
        for c in (1-step**2,Q(1,2)):
            q=sum(z>c**k for z in pairs)
            if c==1-step**2:
                assert sum(z==c**k for z in pairs)>0
            for a in (0,2,4,10):
                z=sum(v**a for v in f)**k
                assert z==sum(x**a for x in pairs)
                assert 0<q*c**(a*k)<=z
                assert sum(v**(a//2) for v in f)**k<=7**k*z
                tests+=1
print("Actual grid count and moment checks",tests)
print("Checks passed")
