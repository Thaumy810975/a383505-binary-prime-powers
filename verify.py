#!/usr/bin/env python3
"""Verify minima, the supplied witnesses, and the binary compression identity."""

from array import array
from csv import DictReader
from itertools import product
from math import comb
from pathlib import Path
from random import Random

from construct import ordered_columns, witness
from decide import minimum


def arguments(e, c):
    n = 1 << e
    return n * (n*c - 1), n*c


def odd_prefixes(n, stop):
    value = 1
    yield value
    for u in range(1, stop + 1):
        if u % 2:
            value = (value * u) % n
        yield value


def units_in_factorial(x, n, lookup):
    units = 1
    while x:
        units = units * lookup[x % n] % n
        x //= 2
    return units


def binomial_mod(x, y, n, lookup):
    z = x - y
    valuation = y.bit_count() + z.bit_count() - x.bit_count()
    if valuation >= n.bit_length() - 1:
        return 0
    numerator = units_in_factorial(x, n, lookup)
    denominator = units_in_factorial(y, n, lookup) * units_in_factorial(z, n, lookup)
    return (numerator << valuation) * pow(denominator, -1, n) % n


def lookup_for_queries(n, queries):
    # Use shorter blocks than the C++ search, retaining quadratic terms.
    e = n.bit_length() - 1
    block = 1 << ((e + 2) // 3)
    products = list(odd_prefixes(n, block))
    single = [0]
    pairs = [0]
    for u in range(1, block + 1):
        v = pow(u, -1, n) if u % 2 else 0
        pairs.append((pairs[-1] + v * single[-1]) % n)
        single.append((single[-1] + v) % n)
    a = block * single[-1]
    b = block**2 * pairs[-1]
    required = {0}
    for initial in queries:
        x = initial
        while x:
            required.add(x % n)
            x //= 2
    results = {}
    for x in required:
        q, r = divmod(x, block)
        s1 = q * (q - 1) // 2
        s2 = q * (q - 1) * (2*q - 1) // 6
        complete = 1 + a*s1 + b*s2 + a*a*((s1*s1 - s2) // 2)
        step = q * block
        partial = 1 + step * single[r] + step*step * pairs[r]
        results[x] = pow(products[-1], q, n) * complete * products[r] * partial % n
    return results


def compressed_candidate(e, c):
    n = 1 << e
    s = (c & -c).bit_length() - 1
    odd = c >> s
    difference = (n - 1) * odd - 1
    kept_digits = []
    while difference:
        difference, digit = divmod(difference, n)
        if digit or not kept_digits or kept_digits[-1]:
            kept_digits.append(digit)
    compressed = 0
    for digit in reversed(kept_digits):
        compressed = n * compressed + digit
    assert (compressed + 1) % (n - 1) == 0
    return ((compressed + 1) // (n - 1)) << min(s, e - 1)


def check_compression():
    rng = Random(383505)
    count = 0
    for e in range(3, 10):
        n = 1 << e
        lookup = list(odd_prefixes(n, n - 1))
        choices = product(range(11), repeat=2) if e == 3 else (
            tuple(rng.randrange(31) for _ in range(e-1)) for _ in range(200)
        )
        for heights in choices:
            difference = sum((1 << i) * n**h for i, h in enumerate(heights, 1))
            d = (difference + 1) // (n - 1)
            for s in (0, 1, e-1, e+4, 31):
                c = d << s
                reduced = compressed_candidate(e, c)
                assert 1 <= reduced <= c and reduced < n**(2*e-2)
                old = binomial_mod(*arguments(e, c), n, lookup)
                new = binomial_mod(*arguments(e, reduced), n, lookup)
                assert old % 2 == 1 and old == new
                count += 1
    print(f"Compression: {count} structured candidates checked.")


def check_minima():
    path = Path(__file__).with_name("minima.tsv")
    with path.open() as handle:
        records = [tuple(int(row[k]) for k in ("e","c","k"))
                   for row in DictReader(handle, delimiter="\t")]
    assert [e for e, _, _ in records] == list(range(3, 30, 2))
    for e, expected, k in records:
        n = 1 << e
        assert k == n * expected - 1
        if e <= 21:
            lookup = array("I", odd_prefixes(n, n - 1))
            for c in range(1, expected + 1):
                x,y = arguments(e, c)
                assert (binomial_mod(x, y, n, lookup) == n - 1) == (c == expected)
        else:
            x,y = arguments(e, expected)
            lookup = lookup_for_queries(n, (x,y,x-y))
            assert binomial_mod(x, y, n, lookup) == n - 1
    assert comb(*arguments(3, 10)) % 8 == 7
    print("Independent unit-factorial check: all listed minima through e = 21 and every later witness.")


def check_digit_algorithm():
    expected = (1, 3, 79, 47, 1343, 447, 5247, 3839, 295935)
    for e, value in enumerate(expected, 1):
        assert minimum(e) == value
    print("Finite digit algorithm agrees with the minima at e = 1 through 9.")


def check_witnesses():
    cases = range(3, 36)
    for e in cases:
        n = 1 << e
        k = witness(e)
        assert (k+1) % n == 0
        c = (k+1) // n
        x, y = arguments(e, c)
        lookup = lookup_for_queries(n, (x, y, x-y))
        assert binomial_mod(x, y, n, lookup) == n-1, e
        if e % 2:
            order = ordered_columns(e)
            assert sorted(order) == list(range(1, e))
            assert sorted((b-a) % e for a,b in zip(order, order[1:])) == list(range(1,e-1))
            assert c < 1 << (3*e*(e-1)//2+1)
    k = witness(3)
    assert comb(8*k, k+1) % 8 == 7
    print("Constructed witnesses: original congruences verified at e = 3 through 35.")


if __name__ == "__main__":
    check_compression()
    check_minima()
    check_digit_algorithm()
    check_witnesses()
    print("PASS: compression and solution checks.")
