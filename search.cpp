#include <bit>
#include <charconv>
#include <cstdint>
#include <iostream>
#include <string_view>
#include <vector>

using Word = std::uint64_t;

Word invert_odd(Word value) {
    Word inverse = 1;
    for (int bits = 1; bits < 64; bits *= 2)
        inverse *= 2 - value * inverse;
    return inverse;
}

class OddProduct {
public:
    explicit OddProduct(int exponent)
        : precision(exponent), mask((Word{1} << precision) - 1),
          shift((precision + 1) / 2), block(Word{1} << shift),
          products(block + 1, 1), reciprocals(block + 1, 0),
          powers(Word{1} << (precision - shift), 1) {
        for (Word i = 1; i <= block; ++i) {
            products[i] = products[i - 1];
            reciprocals[i] = reciprocals[i - 1];
            if (i & 1) {
                products[i] = (products[i] * i) & mask;
                reciprocals[i] = (reciprocals[i] + invert_odd(i)) & mask;
            }
        }
        for (Word i = 1; i < powers.size(); ++i)
            powers[i] = (powers[i - 1] * products.back()) & mask;
    }

    Word units(Word bound) const {
        // Complete periods contribute 1. Complete blocks within the period
        // have the same product. Only the final partial block needs a correction.
        bound &= mask;
        const Word quotient = bound >> shift;
        const Word remainder = bound & (block - 1);
        const Word correction = 1 + ((quotient * reciprocals[remainder]) << shift);
        return (powers[quotient] * products[remainder] * correction) & mask;
    }

    bool matches(Word top, Word lower) const {
        const Word difference = top - lower;
        Word a = 1, b = 1;
        for (int level = 1; level < precision; ++level) {
            a = (a * units(top << level)) & mask;
            b = (b * units(lower << level) * units(difference << level)) & mask;
        }
        for (Word x = top, y = lower, z = difference; x; x >>= 1, y >>= 1, z >>= 1) {
            a = (a * units(x)) & mask;
            b = (b * units(y) * units(z)) & mask;
        }
        return ((a + b) & mask) == 0;
    }

private:
    int precision;
    Word mask;
    int shift;
    Word block;
    std::vector<Word> products;
    std::vector<Word> reciprocals;
    std::vector<Word> powers;
};

int main(int argc, char** argv) {
    const auto parse = [](std::string_view value, int& result) {
        const auto end = value.data() + value.size();
        const auto [p, error] = std::from_chars(value.data(), end, result);
        return error == std::errc{} && p == end;
    };
    int first = 3, last = 29;
    if (argc > 3 || (argc > 1 && !parse(argv[1], first)) ||
        (argc > 2 && !parse(argv[2], last)) ||
        first < 3 || first > last || last > 29 || first % 2 == 0 || last % 2 == 0) {
        std::cerr << "Usage: search [first_odd_exponent [last_odd_exponent]], range 3..29\n";
        return 1;
    }
    const OddProduct low(5), middle(10), high(15);
    std::cout << "e\tc\tk\n";
    for (int e = first; e <= last; e += 2) {
        const Word n = Word{1} << e;
        const Word limit = 8 * n;
        const OddProduct exact(e);
        Word found = 0;
        for (Word c = 1; c <= limit; ++c) {
            if (c < n && ((c & 1) == 0 || std::bit_width(c) + std::countr_zero(c + 1) != e))
                continue;
            const Word a = n * c - 1;
            if ((c & ~a) != 0) continue;
            if (e > 5 && !low.matches(a, c)) continue;
            if (e > 10 && !middle.matches(a, c)) continue;
            if (e > 15 && !high.matches(a, c)) continue;
            if (exact.matches(a, c)) {
                found = c;
                break;
            }
        }
        if (found == 0) {
            std::cerr << "No solution found for e=" << e << " through c=" << limit << '\n';
            return 2;
        }
        std::cout << e << '\t' << found << '\t' << n * found - 1 << std::endl;
    }
}
