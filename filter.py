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
    early = min(layer + 5, maximum_bits)
    early_tail = right_factor(early)
    inverse_tail = pow(early_tail, -1, initial)
    candidates = []
    last_failure = layer

    def visit(head, depth, total):
        nonlocal last_failure
        if depth < layer:
            for next_head in (2*head, 2*head+1):
                contribution = (1 << depth) * harmonic(next_head, early - depth)
                visit(next_head, depth + 1, total + contribution)
            return

        # The shared high prefix gives all the early left terms through layer bits.
        high_bits = head << (layer + 1)
        low_bits = (total * inverse_tail) % initial
        for middle in (0, initial):
            q = high_bits + middle + low_bits
            subtotal = total
            for i in range(layer, early):
                top = (q >> (shift - i)) if i < shift else (q << (i - shift)) - 1
                subtotal += (1 << i) * harmonic(top, early - i)
                if (subtotal - q * early_tail) % (1 << (i + 1)):
                    last_failure = max(last_failure, i + 1)
                    break
            else:
                candidates.append(q)

    visit(1, 1, 1)
    if not candidates:
        return last_failure
    for bits in range(early + 1, maximum_bits + 1):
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
