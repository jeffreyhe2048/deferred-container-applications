"""Exact interval certificate for the nonlinear C4 matching branch.

No floating-point arithmetic is used for any verification.  The analytic
leaf/P5/triangle reduction and the high-degree induction remain separate.
This file does not modify the endpoint certificate accompanying the paper.
"""
from fractions import Fraction as Q
from itertools import combinations_with_replacement
from math import isqrt, prod

if not __debug__:
    raise RuntimeError("Do not run with -O")

LEFT, RIGHT = Q(444, 1000), Q(44959, 100000)
TARGET = Q(1, 20000)
BASE = [0, 0, 0, 27350, 46970, 61220, 68645, 73503, 76245]
END = [0, 0, 0, 28531, 48905, 61159, 68540, 73441, 76233]
BASE = [Q(x, 10**6) for x in BASE]
END = [Q(x, 10**6) for x in END]
ROOT = {d: Q(isqrt(d * 10**16 // 2), 10**8) for d in range(2, 9)}
assert all(x*x <= Q(d, 2) for d, x in ROOT.items())

def mu(p):
    return 4*p - 4*p*p + 4*p**3 - 2*p**4

def potentials(p):
    t = (p-LEFT)/(RIGHT-LEFT)
    return [x+t*(y-x) for x,y in zip(BASE,END)]

def lower_bound(d, js, l, u):
    ql, qu = 1-u, 1-l
    aa = [l*ql**(j-1) for j in js]
    leaf = sum(aa)-1+prod(1-a for a in aa)
    pl, pu = potentials(l), potentials(u)
    transfer = min(sum(pl[j] for j in js)-d*pl[d],
                   sum(pu[j] for j in js)-d*pu[d])
    path = Q(0)
    if d == 3:
        for i in range(d):
            for k in range(i+1,d):
                j,h = js[i],js[k]
                count = (j-1)*(h-1)-min(j-1,h-1)
                path += count*l**4*ql**(j+h+1)
    loss = Q(0)
    if d >= 4:
        loss = (1-ql**(d-3))*sum(
            4*(j-1)*u**4*qu**(j+4) for j in js)
    return leaf+transfer+path-loss-1+ql**d+mu(l)*ROOT[d]/2

# Analytic side conditions used throughout the closed interval.
assert Q(1,2) < 1-RIGHT < 1-LEFT < Q(2,3)
assert 14*RIGHT*(1-LEFT)**4 < 1
# r(LEFT)=mu(LEFT)/(4 sqrt(2)) > 2/9, by positive squaring.
assert (9*mu(LEFT))**2 > 128
GAP = Q(1, 10**7)
assert mu(LEFT)**2 > 32*(Q(2,9)+19*GAP)**2
assert Q(1,40000) > 195*GAP
assert LEFT**4*(1-RIGHT)**2/2 > 3*GAP
assert LEFT**3/2 > 9*GAP
# The defining endpoint lies inside [LEFT, RIGHT].
f = lambda p: 2-2*p+2*p*p-p**3
assert f(LEFT)**2 > 2 > f(RIGHT)**2
assert all(x >= 0 for x in BASE+END)

patterns = cells = splits = max_depth = 0
worst = Q(1)
for d in range(2,9):
    degree_patterns = 0
    for js in combinations_with_replacement(range(1,9),d):
        if d == 2 and js == (2,2):
            continue
        patterns += 1
        degree_patterns += 1
        stack = [(LEFT, RIGHT, 0)]
        while stack:
            l,u,depth = stack.pop()
            bound = lower_bound(d,js,l,u)
            if bound > TARGET:
                cells += 1
                max_depth = max(max_depth,depth)
                worst = min(worst,bound)
                continue
            assert depth < 24, (d,js,l,u,bound)
            m = (l+u)/2
            splits += 1
            stack.extend(((l,m,depth+1),(m,u,depth+1)))
    print("degree",d,"patterns",degree_patterns,"verified",flush=True)

assert patterns == 12860
print("PASS: all",patterns,"patterns on [111/250, 44959/100000]")
print("Certified uniform strict slack > 1/20000")
print("Validated interval cells:",cells,"splits:",splits,"maximum depth:",max_depth)
print("Degree 1 and (2;2,2) are handled algebraically in the proof.")
