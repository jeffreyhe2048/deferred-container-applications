"""Exact rational local certificate at the C4 matching endpoint.

This verifies the finite inequalities in the accompanying analytic proof;
it does not replace the leaf-excess/P5 argument or the degree induction.
Only Python's standard library is used.
"""
from fractions import Fraction as F
from itertools import combinations_with_replacement
from math import isqrt, prod

if not __debug__:
    raise RuntimeError('Run without -O: exact assertions are the certificate.')

L, U = F(44958, 100000), F(44959, 100000)
QL, QU = 1-U, 1-L
B = {1:F(0), 2:F(0), 3:F(28531,10**6), 4:F(48905,10**6),
     5:F(61159,10**6), 6:F(68540,10**6), 7:F(73441,10**6),
     8:F(76233,10**6)}

# The endpoint solves r(p)=2-sqrt(2), with r increasing on [0,1].
def r(p):
    return 2*p-2*p*p+p*p*p
assert (2-r(L))**2 > 2
assert (2-r(U))**2 < 2
assert 14*U*QU**4 < 1       # triangle compensation
assert 9*L/4 > 1           # deletion at maximum degree >=9
assert F(1,2) < QL < QU < F(2,3)

checked = 0
worst = None
by_degree = {}
for d in range(2,9):
    root_lo = F(isqrt(d*10**16), 10**8)
    assert root_lo*root_lo <= d
    for js in combinations_with_replacement(range(1,9), d):
        if d == 2 and js == (2,2):
            # Here the inequality is equality by the endpoint polynomial.
            continue
        aa = [L*QL**(j-1) for j in js]
        leaf = sum(aa)-1+prod(1-a for a in aa)
        path = F(0)
        if d == 3:
            for i in range(3):
                for k in range(i+1,3):
                    j,h = js[i],js[k]
                    count = (j-1)*(h-1)-min(j-1,h-1)
                    path += count*L**4*QL**(j+h+1)
        loss = F(0)
        if d >= 4:
            loss = (1-QL**(d-3))*sum(
                4*(j-1)*U**4*QU**(j+4) for j in js)
        w_upper = 1-QL**d-L*root_lo
        slack = leaf+path-loss+sum(B[j] for j in js)-d*B[d]-w_upper
        assert slack > F(1,2000), (d,js,slack)
        checked += 1
        if worst is None or slack < worst[0]:
            worst = (slack,d,js)
        if d not in by_degree or slack < by_degree[d][0]:
            by_degree[d] = (slack,js)

# Degree one is exact: leaf/path/loss/w are zero and B[neighbor]>=B[1].
assert all(b >= 0 for b in B.values())
print('PASS:',checked,'nontrivial neighbor-degree multisets')
print('Uniform certified slack > 1/2000')
print('Worst pattern:',worst[1:])
print('Approximate worst slack (display only):',float(worst[0]))
print('Degree-one and degree-two (2,2) patterns are handled algebraically.')
for d, (slack, js) in by_degree.items():
    print('Degree', d, 'strict lower bound', slack.numerator*10**6//slack.denominator,
          '/ 1000000; minimizing pattern', js)
