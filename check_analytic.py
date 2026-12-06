#!/usr/bin/env python3
"""Verify the local counts and analytic bounds using exact rational arithmetic."""
from collections import Counter
from fractions import Fraction as F
from itertools import product
from math import factorial, isqrt


def norm_fibers_at_2():
    odd_classes = (1, 3, 5, 7)
    valuations = (4, 0, 1, 0, 2)
    counts = [Counter() for _ in valuations]
    totals = Counter()
    for a, b, c, d in product(range(8), repeat=4):
        # Doubled Cartesian coordinates of a Hurwitz quaternion.
        twice_q = (2*a + d, 2*b + d, 2*c + d, d)
        s = sum(x*x for x in twice_q)
        assert s % 4 == 0
        u = (s // 4) % 8
        if u not in odd_classes:
            continue
        totals[u] += 1
        powers = [twice_q]
        for _ in range(max(valuations)):
            x, y, z, w = powers[-1]
            powers.append((x-y, x+y, z-w, z+w))
        for r, v in enumerate(valuations):
            coords = powers[v]
            if (all(x % 4 == 2 for x in coords[:r]) and
                    all(x % 8 == 4 for x in coords[r:])):
                counts[r][u] += 1
    assert [totals[u] for u in odd_classes] == [768]*4
    rows = [[ct[u] for u in odd_classes] for ct in counts]
    assert rows == [[512, 512, 512, 512], [0, 0, 16, 0],
                    [64, 0, 64, 0], [0, 0, 0, 64], [512, 512, 512, 512]]
    print('mod 8: order of norm columns =', odd_classes, 'counts =', rows)


def norm_fibers_at_3():
    total, with_two, with_four = Counter(), Counter(), Counter()
    for coords in product(range(9), repeat=4):
        u = sum(x*x for x in coords) % 9
        total[u] += 1
        units = sum(x % 3 != 0 for x in coords)
        if units == 2 and all(x != 0 for x in coords):
            with_two[u] += 1
        if units == 4:
            with_four[u] += 1
    for u in (1, 2, 4, 5, 7, 8):
        assert total[u] == 648
        if u % 3 == 2:
            assert with_two[u] == 288 and F(with_two[u], total[u]) == F(4, 9)
        else:
            assert with_four[u] == 432 and F(with_four[u], total[u]) == F(2, 3)
    print('mod 9: each unit norm fiber has 648 elements; counts are 288 or 432')


def prime_bound():
    small = [p for p in range(5, 601)
             if all(p % d for d in range(2, isqrt(p) + 1))]
    partial = sum(F(1, p*(p-1)) for p in small)
    # Bound primes above 600 by 6k+1 and 6k+5, then apply the integral test.
    tail = F(601, 600) * F(2, 36) * (F(1, 100**2) + F(1, 100))
    upper = partial + tail
    assert upper < F(107, 1000)
    print('prime sum < 0.107')


def endpoint():
    # The truncated exponential series proves log(10^26) < 60.
    assert sum(F(30, 13)**j / factorial(j) for j in range(12)) > 10
    # The bound log(3) > 1 follows by comparing the factorial series with a geometric series.
    n = 10**26
    root = isqrt(n)
    quarter_upper = 3_163_000
    assert root**2 == n and quarter_upper**2 > root
    z = F(60)
    b = lambda t: (1+t/6)*(1+t/3)**2
    c = lambda t: (1+t/6)*(1+t/3)
    j = lambda t: (t*t+11*t+29)/9
    progressions = 64*b(z)*(1+F(13, 6)*(F(quarter_upper,3)+1))/root
    cusp = (5*216*2+5*9*(1+z))*2*(b(z/2)+c(z/2))*128/root
    euler_tail = j(z)/n
    assert progressions < F(71, 1000) and cusp < F(1, 10_000)
    for base, loss in [(F(40, 81), F(51, 8)), (F(20, 27), F(31, 4)),
                       (F(4, 9), F(5))]:
        lower = F(2, 3)*base*(1-loss*F(107, 1000))-progressions-cusp-euler_tail
        assert lower > F(1, 100)
        print('base =', base, 'loss =', loss, 'certified lower margin >',
              F((lower*10000).__floor__(), 10000))


if __name__ == '__main__':
    if not __debug__:
        raise SystemExit('Run without -O or -OO to retain the certificate checks.')
    norm_fibers_at_2()
    norm_fibers_at_3()
    prime_bound()
    endpoint()
