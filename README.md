# A finite search for the binary prime powers in OEIS A383505

## Problem Statement

For each positive integer $n$, let $a(n)$ be the least nonnegative integer $k$ for which $\binom{nk}{k+1}\equiv-1\pmod n$, or $-1$ if no such integer exists. [OEIS A383505](https://oeis.org/A383505).

## Main Result

Every $n=2^e$ with $e\ge1$ has a solution. For odd $e\ge3$ the construction adjusts gaps between binary digits to produce one. For all $e\ge3$, every solution can be reduced to one no larger, of the form $k=nc-1$ with $c<n^{2e-2}$. A finite digit dynamic program returns the exact minimum. For $n=2^{2r+1}$ with $r\ge66$, every solution has $k\ge2^{3r+24}-1$.

The [exact-value table](minima.tsv) covers odd $e$ from 3 through 29. For example, $a(2^{29})=102900643785605119$.

[中文证明](中文证明.md) · [English paper (PDF)](proof.pdf) · [LaTeX source](proof.tex)

## How to Verify

Use Python 3.10+, a C++20 compiler, and Node.js 18+ for the independent harmonic filter. The commands use standard libraries only.

```sh
python3 decide.py 7
python3 construct.py 7
python3 verify.py
python3 filter.py > /tmp/a383505-filter-python.txt
node verify_independent.mjs > /tmp/a383505-filter-node.txt
diff certificate.txt /tmp/a383505-filter-python.txt
diff certificate.txt /tmp/a383505-filter-node.txt
c++ -O3 -std=c++20 search.cpp -o /tmp/a383505-search
/tmp/a383505-search > /tmp/a383505-minima.tsv
diff minima.tsv /tmp/a383505-minima.tsv
```

The first two commands give the minimum `5247` and the constructed witness `175316656127`, respectively. The verifier ends with `PASS: compression and solution checks.` Each comparison should be empty. The full scans to the highest exponents and deepest filter stages may take longer than the other checks. Run `tectonic proof.tex` to rebuild the PDF.

## Proof Overview

Oddness of the coefficient forces a column condition on binary digits. The odd factorial quotient then depends on windows of two adjacent base-$n$ digits. Shortening consecutive zero digits preserves that quotient and makes a complete search possible. To construct a witness, reorder the columns and choose their gaps to control successive bits of the residue. A separate expansion of the factorial products gives a stronger lower bound at large odd exponents.

## AI Assistance Disclosure

Zhang Weizhi directed the investigation. OpenAI Codex developed the argument, wrote and ran the programs, and drafted the materials. The proof and code are supplied for independent review. No independent human review has been recorded.

## License

The code is available under the [MIT License](LICENSE). The paper and documentation are available under [CC BY 4.0](LICENSE-CC-BY-4.0.txt).
