// Independent check using overlapping high and low bits at the initial precision.
const unitSums = new Map();

function invertOdd(a, modulus) {
    let value = 1n;
    for (let known = 2n; known < modulus; known *= known) {
        value = (value * (2n - a * value)) & (modulus - 1n);
    }
    return value;
}

function oddReciprocals(limit, bits) {
    const period = 1n << BigInt(bits);
    const remainder = Number(limit % period);
    if (!unitSums.has(bits)) unitSums.set(bits, [0n]);
    const sums = unitSums.get(bits);
    while (sums.length <= remainder) {
        const next = sums.length;
        const term = next % 2 === 0 ? 0n : invertOdd(BigInt(next), period);
        sums.push((sums.at(-1) + term) % period);
    }
    const fullPeriods = bits === 1 ? limit / period : 0n;
    return (sums[remainder] + fullPeriods) % period;
}

function harmonicFactor(bits) {
    let total = 0n;
    for (let j = 1; j <= bits; j++) {
        const length = 1n << BigInt(j);
        total += (length >> 1n) * oddReciprocals(length - 1n, bits - j + 1);
    }
    return total;
}

function normalizedSum(q, layer, bits) {
    // Write the scaled endpoint with a fictitious b >= bits, then take floors directly.
    const b = BigInt(bits);
    const t = b + BigInt(2 * layer);
    const endpoint = (q << b) - 1n;
    let total = 0n;
    for (let i = 0; i < bits; i++) {
        total += (1n << BigInt(i)) *
            oddReciprocals(endpoint >> (t - BigInt(i)), bits - i);
    }
    return total;
}

function emptyAt(layer, maximum) {
    const place = 1n << BigInt(layer);
    const precision = layer + 1;
    const mod = 2n * place;
    const inverse = invertOdd(harmonicFactor(precision), mod);
    let candidates = [];
    for (let head = place; head < 2n * place; head++) {
        const top = head * place;
        const low = (normalizedSum(top + 1n, layer, precision) * inverse) % mod;
        if (low / place === head % 2n) {
            candidates.push(top + low % place);
        }
    }
    if (candidates.length === 0) return precision;
    for (let bits = precision + 1; bits <= maximum; bits++) {
        const modulus = 1n << BigInt(bits);
        const factor = harmonicFactor(bits);
        candidates = candidates.filter(q =>
            (normalizedSum(q, layer, bits) - q * factor) % modulus === 0n);
        if (candidates.length === 0) return bits;
    }
    throw new Error('Filter did not empty');
}

for (let layer = 1; layer <= 22; layer++) {
    const bits = emptyAt(layer, 2 * layer + 8);
    console.log('Layer ' + layer + ' is empty at ' + bits + ' bits, for r >= ' + (layer + bits) + '.');
}
