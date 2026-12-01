"""Exact certificate for the four-colour two-star inequality.

Only integer and rational arithmetic is used.  This checks local stars of
degree at most four, not graphs of unbounded order.  Run with Python 3.
"""
if not __debug__:
    raise RuntimeError("Run this certificate without Python optimization (-O or -OO).")

from fractions import Fraction as F
from itertools import combinations_with_replacement, permutations

SCALE = 10**6
ROOT_LOWER = (0, SCALE, 1414213, 1732050, 2*SCALE)
assert ROOT_LOWER[2]**2 < 2*SCALE**2
assert ROOT_LOWER[3]**2 < 3*SCALE**2


def log_interval(n):
    """Rigorous interval for log(n), using a range-reduced atanh series."""
    assert n >= 1
    k = n.bit_length()-1

    def series(z):
        total = sum((2*z**(2*j+1)/F(2*j+1) for j in range(16)), F(0))
        tail = 2*z**33 / (33*(1-z*z))
        return total, total+tail

    a, b = series(F(1, 3))
    x, y = series(F(n-2**k, n+2**k))
    return k*a+x, k*b+y


def ceil_fraction(x):
    return -((-x.numerator)//x.denominator)


LOG_UPPER = {n: ceil_fraction(SCALE*log_interval(n)[1]) for n in range(1, 193)}
# The rational certificate constant is strictly below the sharp constant.
assert log_interval(84)[0] > 16*F(1414214, SCALE)*F(1957, 10000)
assert 1414214**2 > 2*SCALE**2

# Rational bounds on the local quotient, one for each degree pair.
BOUND = {(1,1):F(184,1000), (1,2):F(185,1000),
         (1,3):F(180,1000), (1,4):F(157,1000),
         (2,2):F(191,1000), (2,3):F(1957,10000),
         (2,4):F(176,1000), (3,3):F(190,1000),
         (3,4):F(175,1000), (4,4):F(156,1000)}
assert all(x <= F(1957,10000) for x in BOUND.values())


def configurations(k):
    central = (1 << k)-1
    answer = []
    for d in range(1, 5):
        for leaves in combinations_with_replacement(range(1, 16), d-1):
            gram = []
            for i in range(k):
                for j in range(k):
                    colours = [a for a in range(4) if a != i and a != j]
                    value = sum(all((mask >> a) & 1 for mask, a in zip(leaves, word))
                                for word in permutations(colours, d-1))
                    gram.append(value)
            count = sum(gram[i*k+i] for i in range(k))
            if count == 0:
                continue
            degrees = [sum((mask >> i) & 1 for mask in (central,)+leaves)
                       for i in range(4)]
            potential_lower = sum(ROOT_LOWER[a] for a in degrees)
            answer.append((d, leaves, gram, count, potential_lower))
    return answer


def main():
    checked = {key: 0 for key in BOUND}
    exceptional = 0
    sizes = []
    for k in range(1, 5):
        stars = configurations(k)
        sizes.append(len(stars))
        for a in stars:
            d, leaves_a, gram_a, count_a, potential_a = a
            for b in stars:
                e, leaves_b, gram_b, count_b, potential_b = b
                if d > e:
                    continue
                inner = sum(x*y for x, y in zip(gram_a, gram_b))
                if inner == 0:
                    continue
                assert 1 <= inner <= 192
                if k == 4 and d == e == 2 and leaves_a == leaves_b == (15,):
                    assert count_a == count_b == 12 and inner == 84
                    exceptional += 1
                    continue  # The sharp identity, treated symbolically.
                upper = (e-d)*LOG_UPPER[count_a]+d*LOG_UPPER[inner]
                lower = 2*BOUND[d,e]*(e*potential_a+d*potential_b)
                assert upper <= lower, (k, a, b, upper, lower)
                checked[d,e] += 1
    assert sizes == [479, 606, 677, 728]
    assert exceptional == 1
    print('Exact rational certificate PASS')
    print('Local configuration counts:', sizes)
    print('Verified degree-pair counts:', checked)
    print('Total checked:', sum(checked.values()), 'sharp identity:', exceptional)


if __name__ == '__main__':
    main()
