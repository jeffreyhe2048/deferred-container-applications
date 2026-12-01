"""Exact finite checks for the five-colour and random-host sections."""
from collections import defaultdict
from itertools import permutations, product
from math import comb, isqrt, sqrt, log

R = {(1,1):70,(1,2):120,(1,3):167,(1,4):212,(1,5):255,
     (2,4):341,(2,5):408,(3,4):457,(3,5):543,(4,4):565,
     (4,5):669,(5,5):790}

def rectangles(a,b):
    rows=[(tuple(1<<i for i in row),int(4 in row))
          for row in permutations(range(5), b)]
    out=[0]*(a+1)
    def add_row(k, masks, count):
        if k==a:
            out[count]+=1
            return
        for bits,five in rows:
            if all(not x&y for x,y in zip(bits,masks)):
                add_row(k+1,tuple(x|y for x,y in zip(bits,masks)),count+five)
    add_row(0,(0,)*b,0)
    return tuple(out)

def evalnum(c,u,d):
    return sum(x*u**i*d**(len(c)-1-i) for i,x in enumerate(c))

def lower_ratio(a,b,r,s):
    z=10**8
    w=[isqrt(i*z*z) for i in range(6)]
    return (a*w[b]+b*w[a])*s>4*(w[2]+1)*r

def upper_ratio(a,b,r,s):
    z=10**8
    w=[isqrt(i*z*z) for i in range(6)]
    return (a*(w[b]+1)+b*(w[a]+1))*s<4*w[2]*r

def derivative_difference(a,b,R,S):
    out=[0]*(len(a)+len(b)-2)
    for i,x in enumerate(a):
        for j,y in enumerate(b):
            if i+j:
                out[i+j-1]+=(S*i-R*j)*x*y
    return tuple(out)

P={(a,b):rectangles(a,b) for a in range(1,6) for b in range(a,6)}
Q=P[2,2]
assert Q==(84,144,32)
assert P[3,3]==(1056,7776,14256,4392)
assert P[2,3]==(264,1008,648)
for (a,b),r in R.items():
    assert lower_ratio(a,b,r,200)
    poly=P[a,b]
    for j in range(10):
        assert evalnum(poly,j+1,10)**200*10**(2*r) < evalnum(Q,j,10)**r*10**(200*(len(poly)-1))

for a,b,lo_i,lo_d,hi_i,hi_d in [(2,3,1362,1000,1363,1000),(3,3,183,100,919,500)]:
    assert lower_ratio(a,b,lo_i,lo_d) and upper_ratio(a,b,hi_i,hi_d)
    c=derivative_difference(P[a,b],Q,hi_i,hi_d)
    assert c[0]+sum(min(0,x) for x in c[1:])>0
    print(f"derivative coefficients {a},{b}:",c)
assert 1920**1000 < 260**1362
assert 1056**100 < 84**183 and 260**919 < 27480**500
for key,val in P.items():
    print(key,val,R.get(key,""))
print("120 exact block comparisons passed")

def random_coeffs(t):
    out=[0]*(t*t+1)
    for G in range(1<<(t*t)):
        states={0}
        for i in range(t):
            states |= {s|1<<j for s in states for j in range(t)
                       if (G>>(i*t+j))&1 and not ((s>>j)&1)}
        out[G.bit_count()]+=max(s.bit_count() for s in states)
    return out

a=random_coeffs(2)
b=random_coeffs(3)
assert a==[0,4,8,8,2] and b==[0,9,54,168,288,333,246,108,27,3]
ae=[sum(a[i]*comb(5,j-i) for i in range(5) if 0<=j-i<=5) for j in range(10)]
signs=[32*x*x-108*y*y for x,y in zip(b,ae)]
assert all(x>0 for x in signs[1:4]) and all(x<0 for x in signs[4:])
def percolation_num(c,u,d):
    return sum(x*u**i*(d-u)**(len(c)-1-i) for i,x in enumerate(c))
assert 32*percolation_num(b,3612236645,10**10)**2 > 108*percolation_num(ae,3612236645,10**10)**2
assert 32*percolation_num(b,3612236646,10**10)**2 < 108*percolation_num(ae,3612236646,10**10)**2
print("Exact random-host comparison and bracket passed")

from decimal import Decimal as D, localcontext
with localcontext() as ctx:
    ctx.prec=55
    def value(poly,x):
        return sum(D(c)*x**i for i,c in enumerate(poly))
    def difference(x):
        return value(P[3,3],x).ln()/(6*D(3).sqrt())-value(Q,x).ln()/(4*D(2).sqrt())
    low, high = D("0.98330045968"), D("0.98330045970")
    assert difference(low)<0<difference(high)
    print("Numerical weighted crossing bracket:", low, high)
