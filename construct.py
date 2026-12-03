#!/usr/bin/env python3
"""Construct a solution for every power of two in OEIS A383505."""

from argparse import ArgumentParser
from math import prod


class OddProducts:
    def __init__(self, e):
        self.modulus = 1 << e
        self.block = 1 << ((e + 1) // 2)
        self.products = [1]
        self.reciprocals = [0]
        for u in range(1, self.block + 1):
            factor = u if u % 2 else 1
            inverse = pow(u, -1, self.modulus) if u % 2 else 0
            self.products.append(self.products[-1] * factor % self.modulus)
            self.reciprocals.append((self.reciprocals[-1] + inverse) % self.modulus)
        self.block_powers = [1]
        for _ in range(1, self.modulus // self.block):
            self.block_powers.append(self.block_powers[-1] * self.products[-1] % self.modulus)

    def prefix(self, x):
        q, r = divmod(x % self.modulus, self.block)
        return (self.block_powers[q] * self.products[r] *
                (1 + q * self.block * self.reciprocals[r])) % self.modulus

    def factorial(self, x):
        value = 1
        while x:
            value = value * self.prefix(x) % self.modulus
            x >>= 1
        return value


def ordered_columns(e):
    half = (e - 1) // 2
    graceful = [1 + i//2 if i % 2 == 0 else half - i//2 for i in range(half)]
    cycle = graceful + [half + a for a in reversed(graceful)]
    cut = next(i for i, a in enumerate(cycle) if (cycle[(i+1) % len(cycle)] - a) % e == e-1)
    return cycle[cut+1:] + cycle[:cut+1]


def witness(e):
    if e < 1:
        raise ValueError("e must be positive")
    if e == 1:
        return 1
    n = 1 << e
    if e % 2 == 0:
        return n * ((1 << (e // 2)) - 1) - 1

    units = OddProducts(e)
    columns = ordered_columns(e)
    gaps = [(b-a) % e for a,b in zip(columns, columns[1:])]
    positions = {gap: i for i, gap in enumerate(gaps)}
    lengths = [gap + e for gap in gaps]
    start = e + columns[0]

    def encoded_difference():
        position = start
        result = 1 << start
        for gap in lengths:
            position += gap
            result |= 1 << position
        return result

    def zero_padding(x):
        return prod(units.prefix(x << h) for h in range(1, e)) % n

    def target(s):
        ones = prod(units.prefix((1 << h) - 1) for h in range(1, s+1))
        denominator = ones * zero_padding((1 << s) - 1)
        return zero_padding(n - 1) * pow(denominator, -1, n) % n

    s = e - 2
    required = target(s)
    for d in range(1, e - 1):
        residue = units.factorial(encoded_difference())
        if (residue - required) % (1 << (d+1)):
            lengths[positions[d]] = d

    difference = encoded_difference()
    residue = units.factorial(difference)
    if residue != required:
        s += 1
    if residue != target(s):
        raise ArithmeticError("The constructed residue does not match")
    odd, remainder = divmod(difference + 1, n - 1)
    if remainder:
        raise ArithmeticError("The column positions do not form a valid candidate")
    return n * (odd << s) - 1


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("e", type=int, help="positive exponent of two")
    args = parser.parse_args()
    if args.e < 1:
        parser.error("e must be positive")
    print(witness(args.e))
