"""Verify the short-interval estimates and the small five-square certificate."""

from fractions import Fraction
from math import gcd, isqrt


def require(condition, message):
    if not condition:
        raise ArithmeticError(message)


def prime_count(limit):
    is_prime = bytearray([1]) * (limit + 1)
    is_prime[:2] = b'\0\0'
    for prime in range(2, isqrt(limit) + 1):
        if is_prime[prime]:
            start = prime * prime
            count = (limit - start) // prime + 1
            is_prime[start::prime] = bytes(count)
    return sum(is_prime)


def small_exceptions(bound):
    squares = [
        root * root
        for root in range(1, isqrt(bound) + 1)
        if all(root % (d*d) for d in range(2, isqrt(root) + 1))
    ]
    mask = (1 << (bound + 1)) - 1
    sums = 1
    for _ in range(5):
        extended = 0
        for square in squares:
            extended |= (sums << square) & mask
        sums = extended
    packed = sums.to_bytes((bound + 8) // 8, 'little')
    exceptions = []
    for n in range(5, bound + 1):
        allowed = n % 8 in (0, 1, 3, 5, 6) or n % 32 == 20
        reached = packed[n // 8] & (1 << (n % 8))
        if allowed and not reached:
            exceptions.append(n)
    return exceptions


def verify():
    odd_low, odd_high = 79132, 2266474965190714124
    mixed_low, mixed_high = 8434, 735142075340360642
    exceptions = small_exceptions(10**6)
    require(exceptions == [6, 9, 33], 'Unexpected exceptions in the small range')
    print('Exceptions through 10^6:', *exceptions)

    # (Maximum endpoint, interval length, prime cutoff, progression modulus,
    #  expected rational lower bound on the number of squarefree roots.)
    cases = [
        (10**13, 30000, 40000, 2, Fraction(3920)),
        (5 * 10**12, 18000, 35000, 2, Fraction(47784, 49)),
        (10**13, 150000, 40000, 16, Fraction(2045)),
    ]
    for maximum, length, cutoff, modulus, expected in cases:
        require(length < 4 * cutoff, 'Large-prime spacing condition failed')
        lower = (
            Fraction(3 * length, 4 * modulus)
            - prime_count(cutoff)
            - Fraction(maximum, cutoff**2 * gcd(modulus, 8))
            - 2
        )
        require(lower == expected and lower > 0, 'Interval estimate failed')
        # This stronger inequality implies sqrt(n-L)/s > length for every row.
        require(10**14 - 4 * odd_low > (2 * length)**2,
                'A root search interval crosses zero')
        print(f'd={modulus}, X={maximum}, H={length}, Y={cutoff}, lower={lower}')

    width = min(odd_high - odd_low, mixed_high - mixed_low)
    require(2 * 10**13 * 30000 < width, 'Insufficient width for an odd root')
    require(4 * 10**13 * 18000 < width, 'Insufficient width for an even root')
    require(2 * 10**13 * 150000 < 4 * (odd_high - odd_low),
            'Insufficient width for the specified odd residue')
    require(10**6 - 7**2 >= max(4 * odd_low, mixed_low),
            'Small roots do not connect at 10^6')
    require(10**14 <= min(odd_high, mixed_high), 'Small-root upper endpoint failed')
    require({r*r % 32 for r in (1, 3, 5, 7)} == {1, 9, 17, 25},
            'Incomplete list of odd squares modulo 32')
    print('Interval and endpoint checks passed.')


if __name__ == '__main__':
    verify()
