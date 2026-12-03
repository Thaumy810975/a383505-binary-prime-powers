#!/usr/bin/env python3
"""Compute A383505(2**e) by a finite digit dynamic program."""

from argparse import ArgumentParser
from functools import cache
from math import prod


def minimum(exponent):
    if exponent == 1:
        return 1
    if exponent == 2:
        return 3
    n = 1 << exponent
    residue_mask = n - 1
    columns = n - 2
    prefixes = [1] * n
    for i in range(1, n):
        prefixes[i] = prefixes[i-1] * (i if i % 2 else 1) % n

    @cache
    def weight(a, b):
        """Product of the windows beginning in digit a, followed by digit b."""
        return prod(prefixes[(a >> h) | ((b << (exponent-h)) & residue_mask)]
                    for h in range(exponent)) % n

    def zero_padding(x):
        return prod(prefixes[(x << h) & residue_mask]
                    for h in range(1, exponent)) % n

    def one_padding(x, length):
        return prod(prefixes[(((x+1) << h) - 1) & residue_mask]
                    for h in range(1, min(length, exponent - 1) + 1)) % n

    best = None
    for first in range(0, n, 2):
        low_odd_digit = n - 1 - first
        numerator = (one_padding(low_odd_digit - 1, exponent - 1) *
                     zero_padding(n - 1) *
                     pow(low_odd_digit * zero_padding(low_odd_digit), -1, n)) % n
        target = []
        for s in range(exponent):
            low_difference = ((first + 1) << s) - 1
            rest = one_padding(first, s) * zero_padding(low_difference)
            target.append((-numerator * pow(rest, -1, n)) % n)

        # A state records used columns, the last digit, and the residue before
        # counting windows that start in that digit.
        states = {(first, first, 1): first}
        place = n
        for length in range(1, 2*exponent - 1):
            next_states = {}
            for (used, last, residue), partial in states.items():
                if used == columns:
                    terminal = residue * weight(last, 0) % n
                    odd = (partial + 1) // (n - 1)
                    for s, wanted in enumerate(target):
                        if terminal == wanted:
                            c = odd << s
                            if best is None or c < best:
                                best = c
                    continue

                if length == 2*exponent - 2:
                    continue
                remaining = columns ^ used
                digit = remaining
                while digit or last:
                    key = (used | digit, digit, residue * weight(last, digit) % n)
                    value = partial + digit * place
                    previous = next_states.get(key)
                    if previous is None or value < previous:
                        next_states[key] = value
                    if not digit:
                        break
                    digit = (digit - 1) & remaining
            states = next_states
            if not states:
                break
            place *= n

    return -1 if best is None else n * best - 1


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("e", type=int, help="positive exponent of two")
    args = parser.parse_args()
    if args.e < 1:
        parser.error("e must be positive")
    print(minimum(args.e))
