"""Numerical diagnostics for the cardinal correction in dimension one.
mpmath only.  To avoid substituting a frequency grid for a proof, all
sampling statements below describe finite tests.  Nonintegral exponents
are included.  The last test is an exact, independent cancellation test.
"""
import mpmath as m
from fractions import Fraction as Q
from itertools import product
if not __debug__:
    raise RuntimeError("Assertions must be enabled")
m.mp.dps=90
two=m.mpf(2)
for raw in ("18.5","32","57.25","80"):
    a=m.mpf(raw)
    nu=a+m.mpf("0.5")
    J=m.beta(m.mpf("0.5"),a+1)
    w=m.besseljzero(nu+1,1)
    amp=two**nu*m.gamma(nu+1)
    def H(q):
        return amp*m.besselj(nu,q)/q**nu if q else m.mpf(1)
    def Hp(q):
        return -amp*m.besselj(nu+1,q)/q**nu
    r=-H(w)
    assert r>0
    # Differentiate the finite real-space grid sum, with a margin
    # at the support boundary.  This avoids truncating a Fourier series
    # when tuning the reciprocal period.
    M=int(m.ceil(w/(2*m.pi)))+3
    def grid(step):
        return step*(1+2*m.fsum(max(0,1-(j*step)**2)**a for j in range(1,M+1)))/J
    origin=2*m.pi/w
    step=m.findroot(lambda s:m.diff(grid,s),(origin*(1-m.mpf("1e-5")),origin*(1+m.mpf("1e-5"))))
    assert abs(m.diff(grid,step))<r*m.mpf("1e-42") and m.diff(grid,step,2)>0
    omega=2*m.pi/step
    value=grid(step)
    assert 0<value<1
    def p(t):
        return step*max(0,1-step**2*t*t)**a/J
    def d(t):
        return m.fsum((j+1)*p(j+t) for j in range(-M,M+1))-(1-t)*value
    assert abs(d(0))+abs(d(1))<m.mpf("1e-83")
    harmonics=56
    samples=[(j,H(omega*j),omega*Hp(omega*j)) for j in range(1,harmonics+1)]
    assert abs(1-value+2*m.fsum(x for j,x,y in samples))<r*m.mpf("1e-24")
    s1=m.fsum(j*y for j,x,y in samples)
    assert abs(s1)<r*m.mpf("1e-23")
    def corr(t):
        return (1-t)*(1-value+2*m.fsum(x*m.cospi(2*j*t) for j,x,y in samples))-m.fsum(y*m.sinpi(2*j*t) for j,x,y in samples)/m.pi
    # A quadrature on the exact correction from the finite grid sum,
    # split at both support knots.  No Bessel samples enter d.
    breaks=sorted(set([m.mpf(0),m.mpf(1),1/step%1,(-1/step)%1]))
    count=0
    largest=m.mpf(0)
    for i in list(range(1,20))+[m.mpf("0.0001"),m.mpf("19.9999")]:
        t=i/m.mpf(20)
        z=d(t)
        assert 0<z<p(t)
        largest=max(largest,abs(z-corr(t))/r)
    assert largest<m.mpf("1e-23")
    # Use a separate Gauss quadrature for F-D and its derivative at
    # integers and on both sides of the nearest integer.
    X,W=m.gauss_quadrature(84,"legendre")
    nodes=[]
    for lo,hi in zip(breaks,breaks[1:]):
        for x,wt in zip(X,W):
            t=(hi+lo+(hi-lo)*x)/2
            nodes.append((t,(hi-lo)*wt*d(t)))
    def dhat(y):
        return m.fsum(q*m.cospi(2*t*y) for t,q in nodes)
    def derivative(y):
        return -2*m.pi*m.fsum(t*q*m.sinpi(2*t*y) for t,q in nodes)
    for i in range(1,8):
        assert abs(H(omega*i)-dhat(i))<r*m.mpf("1e-25")
        assert abs(omega*Hp(omega*i)-derivative(i))<r*m.mpf("1e-25")
        for side in ("-0.49","-0.000001","0.000001","0.49"):
            y=i+m.mpf(side)
            assert H(omega*y)>dhat(y)
            count+=1
    print("a",raw,"spacing",m.nstr(step,17),"gain/(2r)",m.nstr(-m.log(value)/(2*r),16))
    print("Seven double contacts and",count,"nearby positive values. Scaled correction gap below 1e-23")

# Five formal moment cancellations. The odd derivative samples have
# zero first moment even after summing both sides of the origin.
tests=0
for a,b in product(range(-3,4),repeat=2):
    e={-2:a,2:a,-1:b,1:b,0:-2*a-2*b}
    g={-2:b,2:-b,-1:-2*b,1:2*b,0:0}
    for k in (0,1):
        assert sum(i**k*c for i,c in e.items())==0
    for k in (0,1,2):
        assert sum(i**k*c for i,c in g.items())==0
    for y in [Q(13,2),Q(39,2),Q(1001,3)]:
        f=sum(e[i]/(y-i)**2+g[i]/(y-i) for i in e)
        z=sum(e[i]*(1/(y-i)**2-1/y**2-2*i/y**3)
              +g[i]*(1/(y-i)-1/y-i/y**2-i*i/y**3) for i in e)
        assert f==z
        tests+=1
print("Exact cancellation tests",tests)
print("Checks passed")
