# Euler Products with Integral Weil Factors and Nonintegral Logarithmic Residues

Sole author: omoriray. Local preprint and reproducibility materials, MIT license.

[Paper](paper/main.pdf) | [Submission copy](paper/tlms-submission.pdf) |
[Source](paper/main.tex) | [Certificates](scripts/verify_certificates.py)

## Results

1. The introduction gives the residue criterion and the precedent of
   Dokchitser and Dokchitser, Remark 4.
2. Theorem A exhibits a rational fourfold that is a square at every
   completion. A simple zero on the critical line at a height strictly
   between 1.36 and 1.37 gives a residue of 1/2 for the root.
3. Theorem B uses Mellin inversion and Bessel estimates to exclude
   both reflection signs independently of zero localization.
4. Theorem C constructs quadratic Weil factors with integral traces
   and residues of sqrt(2). Their logarithmic derivative has cubic
   Nevanlinna growth as an upper bound and fails the linear area test.
5. Proposition D gives the single-prime contrast via classical Hankel
   rationality and the Gauss congruence argument of Minton.
6. The scope discussion separates local arithmetic from global realization.
   The appendix records error budgets and exact interpolation maxima.

## Reproduce

From this directory run

```sh
python -B -X utf8 scripts/verify_certificates.py
node .github/check.mjs
```

The first command uses only Python's standard library (Python 3.9 or
later). Keep assertions enabled. It recomputes local polynomials at
669 primes, coefficients through 5000, eight Bessel bounds with tails,
the midpoint certificates and the three rational grid maxima.

The second command runs the first, checks source equality, citations
and labels, then builds both editions. Tested with Python 3.13,
Node.js 24 and Tectonic 0.17.0. Tectonic needs its standard bundle
or a populated cache. No package installation or PDF text extractor
is needed with these tools available. The empty Fontconfig configuration
lets Tectonic use the bundled TeX fonts on Windows.

Both TeX files are identical. After editing one, synchronize the other
before checking. The checker rejects warnings and bad boxes and compares
TeX page counts with PDF page objects. It wraps the Tectonic Flate
streams in ASCIIHex, updates the cross-reference stream and verifies
the compressed payloads byte for byte. This step targets the PDF layout
produced by the tested Tectonic version. It checks every repository file
outside Git internals for ASCII bytes.

## Scope of the source review

The standalone paper uses no unpublished preprint as a theorem input.
Two review items (m16 and m17) concern a separate finite-family argument.
Its quantitative pole count would require the external estimate identified
in the review as EQ lines 11652-11655. Its proposed starting data were
the Jacobian of y^2 = x^5 + x^3 + x^2 + x + 1 and the nonreal S7
splitting field of x^7 - x - 1. Neither the pole count nor the
finite-family assertion is claimed here.

The checks certify finite computations under the error bounds in the
paper. They do not establish publication priority or replace peer review.
See Section 1.1 for the methodology and assistance disclosure.
