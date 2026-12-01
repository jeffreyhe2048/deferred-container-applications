"""Exact finite certificate for four strong colours and one weak colour.

Companion certificate for the explicit fifth-colour activity interval.
It certifies the nonexceptional two-star quotient at
lambda = 1/1000 by the fixed rational 1958/10000 < log(84)/(16 sqrt(2)).
Monotonicity then covers 0 < lambda <= 1/1000.  The exceptional pair of
full-strong-list degree-two stars has the sharp identity
D = 84 + 144 lambda + 32 lambda^2 and is treated symbolically.

Dependencies: Python 3 and NumPy.  All comparisons use bounded int64
arithmetic or fractions.Fraction; no floating-point operation is used.
Run without -O.  NumPy performs only exact integer matrix operations.
"""
if not __debug__:
    raise RuntimeError("Run without -O or -OO.")

from fractions import Fraction as F
from itertools import combinations_with_replacement, permutations
import numpy as np

ACTIVITY_DEN = 1000
SCALE = 10**6
BOUND_NUM = 1958
BOUND_DEN = 10000
ROOT_LOWER = (0, SCALE, 1414213, 1732050, 2*SCALE, 2236067)
for j in (2, 3, 5):
    assert ROOT_LOWER[j]**2 < j*SCALE**2


def log_integer_interval(n):
    assert n >= 1
    k = n.bit_length()-1

    def series(z):
        low = sum((2*z**(2*j+1)/F(2*j+1) for j in range(16)), F(0))
        return low, low + 2*z**33/(33*(1-z*z))

    a, b = series(F(1, 3))
    x, y = series(F(n-2**k, n+2**k))
    return k*a+x, k*b+y


def ceil_fraction(x):
    return -((-x.numerator)//x.denominator)


def log_upper_scaled(n, d):
    """An integer upper bound on SCALE * log(n/d), also when n < d."""
    return ceil_fraction(SCALE*(log_integer_interval(n)[1] -
                               log_integer_interval(d)[0]))


assert 1414214**2 > 2*SCALE**2
assert log_integer_interval(84)[0] > 16*F(1414214, SCALE)*F(BOUND_NUM, BOUND_DEN)


def configurations(k):
    """Enumerate strong-list multisets; add weak colour 4 to every edge."""
    central = (1 << k)-1
    answer = []
    for degree in range(1, 6):
        for leaves in combinations_with_replacement(range(1, 16), degree-1):
            b0, b1, cross = [], [], []
            for i in range(k):
                for j in range(k):
                    counts = [0, 0]
                    palette = [a for a in range(5) if a != i and a != j]
                    for word in permutations(palette, degree-1):
                        if all(a == 4 or (mask >> a) & 1
                               for mask, a in zip(leaves, word)):
                            counts[int(4 in word)] += 1
                    b0.append(counts[0])
                    b1.append(counts[1])
                cross.append(sum(
                    all((mask >> a) & 1 for mask, a in zip(leaves, word))
                    for word in permutations([a for a in range(4) if a != i],
                                             degree-1)))
            ww = sum(all((mask >> a) & 1 for mask, a in zip(leaves, word))
                     for word in permutations(range(4), degree-1))
            a0 = sum(b0[i*k+i] for i in range(k))
            a1 = sum(b1[i*k+i] for i in range(k))+ww
            if a0+a1 == 0:
                continue
            degrees = tuple(sum((mask >> i) & 1 for mask in (central,)+leaves)
                            for i in range(4))
            potential = sum(ROOT_LOWER[a] for a in degrees)
            answer.append((degree, leaves, tuple(b0), tuple(b1),
                           tuple(cross), ww, a0, a1, potential))
    return answer


def main():
    checked = {(d, e): 0 for d in range(1, 6) for e in range(d, 6)}
    sizes = []
    sharp = 0
    # Rounding D upwards to the next tenth reduces the log table to 3000
    # entries.  The exact comparisons below certify that this coarser bound
    # still suffices.  No favourable numerical rounding is assumed.
    log_d = np.array([0]+[log_upper_scaled(i, 10) for i in range(1, 3001)],
                     dtype=np.int64)
    for k in range(1, 5):
        stars = configurations(k)
        sizes.append(len(stars))
        degrees = np.array([s[0] for s in stars], dtype=np.int64)
        potential = np.array([s[8] for s in stars], dtype=np.int64)
        a_num = [ACTIVITY_DEN*s[6]+s[7] for s in stars]
        assert min(a_num) > 0 and max(a_num) <= 120000
        log_a_cache = {a: log_upper_scaled(a, ACTIVITY_DEN) for a in set(a_num)}
        log_a = np.array([log_a_cache[a] for a in a_num], dtype=np.int64)
        ss = np.array([[ACTIVITY_DEN*x+y for x, y in zip(s[2], s[3])]
                       for s in stars], dtype=np.int64)
        cross = np.array([s[4] for s in stars], dtype=np.int64)
        ww = np.array([[s[5]] for s in stars], dtype=np.int64)
        left = np.concatenate((ss, 2*ACTIVITY_DEN*cross, ww), axis=1)
        right = np.concatenate((ss, cross, ww), axis=1)
        # These a priori bounds make all matrix products and comparisons
        # below safe in signed 64-bit arithmetic.
        assert left.shape[1] <= 21
        assert int(np.max(left)) <= 120000
        assert int(np.max(right)) <= 120000
        assert int(np.max(potential)) <= 9*SCALE
        assert int(np.max(np.abs(log_a))) <= 20*SCALE
        assert int(np.max(np.abs(log_d))) <= 20*SCALE
        # Thus each inner product is < 4e11, each quotient numerator has
        # absolute value < 2e8, and each final comparison is < 2e12.
        for start in range(0, len(stars), 128):
            inds = np.arange(start, min(start+128, len(stars)))
            inner_num = left[inds] @ right.T
            valid = (degrees[inds, None] <= degrees[None, :]) & (inner_num > 0)
            assert int(np.max(inner_num)) <= 300*ACTIVITY_DEN**2
            if k == 4:
                for x, ix in enumerate(inds):
                    if stars[int(ix)][0:2] == (2, (15,)):
                        for iy, s in enumerate(stars):
                            if s[0:2] == (2, (15,)):
                                assert stars[int(ix)][6:8] == (12, 8)
                                assert s[6:8] == (12, 8)
                                assert int(inner_num[x, iy]) == 84144032
                                valid[x, iy] = False
                                sharp += 1
            # D = inner_num / 10^6.  ceil(inner_num / 10^5)/10 >= D.
            index = (inner_num+100000-1)//100000
            upper = ((degrees[None, :]-degrees[inds, None])*log_a[inds, None]
                     + degrees[inds, None]*log_d[index])
            lower = 2*BOUND_NUM*(degrees[None, :]*potential[inds, None]
                                + degrees[inds, None]*potential[None, :])
            failure = valid & (BOUND_DEN*upper > lower)
            if np.any(failure):
                x, y = map(int, np.argwhere(failure)[0])
                raise AssertionError((k, stars[int(inds[x])], stars[y],
                                      int(inner_num[x, y]),
                                      int(BOUND_DEN*upper[x, y]),
                                      int(lower[x, y])))
            for d, e in checked:
                checked[d, e] += int(np.count_nonzero(
                    valid & (degrees[inds, None] == d) & (degrees[None, :] == e)))
        print("Central strong-list size", k, "configurations", len(stars), flush=True)
    assert sizes == [3116, 3394, 3596, 3758]
    assert sharp == 1
    print("Exact weighted rational certificate PASS")
    print("Local configuration counts:", sizes)
    print("Verified degree-pair counts:", checked)
    print("Total checked:", sum(checked.values()), "sharp identities:", sharp)
    print("Certified interval: 0 < lambda <= 1/1000")


if __name__ == "__main__":
    main()
