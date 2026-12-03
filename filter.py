"""Binary harmonic filters for odd exponents in OEIS A383505."""

_prefix = {}


def harmonic(x, bits):
    """Sum of reciprocals of odd integers through x, modulo 2**bits."""
    modulus = 1 << bits
    periods, remainder = divmod(x, modulus)
    sums = _prefix.setdefault(bits, [0])
    for u in range(len(sums), remainder + 1):
        inverse = pow(u, -1, modulus) if u % 2 else 0
        sums.append((sums[-1] + inverse) % modulus)
    return (sums[remainder] + (periods if bits == 1 else 0)) % modulus


def right_factor(bits):
    return sum((1 << (j - 1)) * harmonic((1 << j) - 1, bits - j + 1)
               for j in range(1, bits + 1)) % (1 << bits)


def left_factor(q, shift, bits):
    return sum((1 << i) * harmonic(
        (q >> (shift - i)) if i < shift else (q << (i - shift)) - 1,
        bits - i,
    ) for i in range(bits)) % (1 << bits)


def first_empty_filter(layer, maximum_bits):
    """For t=r+layer, find a precision ruling out all odd multipliers."""
    shift = 2 * layer
    initial = 1 << layer
    inverse_tail = pow(right_factor(layer), -1, initial)
    candidates = []
    for head in range(initial // 2, initial):
        high_bits = head << (layer + 1)
        low_bits = (left_factor(high_bits, shift, layer) * inverse_tail) % initial
        candidates.extend((high_bits + low_bits, high_bits + initial + low_bits))
    for bits in range(layer + 1, maximum_bits + 1):
        tail = right_factor(bits)
        modulus = 1 << bits
        candidates = [q for q in candidates
                      if (left_factor(q, shift, bits) - q * tail) % modulus == 0]
        if not candidates:
            return bits
    return None


if __name__ == "__main__":
    for layer in range(1, 23):
        needed = first_empty_filter(layer, 2*layer + 8)
        if needed is None:
            raise RuntimeError(f"Layer {layer} remains at the tested precision")
        print(f"Layer {layer} is empty at {needed} bits, for r >= {layer + needed}.")
