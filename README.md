# Euler Products with Integral Weil Factors and Nonintegral Logarithmic Residues

**Preprint v2.0.1** by **omoriray**, sole author responsible for the
mathematics, manuscript and code. Distributed under the [MIT license](LICENSE).

[Paper](paper/main.pdf) | [Submission copy](paper/tlms-submission.pdf) |
[Source](paper/main.tex) | [Submission source](paper/tlms-submission.tex) |
[Certificates](scripts/verify_certificates.py)

## Results

When the logarithmic derivative of a nonzero germ extends to the plane
with only simple poles, the germ has a single-valued meromorphic
continuation exactly when all residues are integers. The paper tests what
integral local factors and analytic growth bounds imply about those residues.

- **Theorem A.** A rational abelian fourfold is a square over every
  completion. Its four elliptic factors have central orders 0, 0, 1, 1.
  Exactly one has a zero on the critical line between heights 1.36 and
  1.37. It is simple, giving residue 1/2 for the logarithmic derivative
  of the square root. Its absolute disk mean is 2 log R + O(1).
- **Theorem B.** Two Bessel sums exclude both possible reflection signs
  for a completed square root, independently of the zero calculation.
- **Theorem C.** For every positive integer m, a character product gives
  residue 1/m at one with reciprocal Weil denominators of degree
  2 rad(m) at every prime. The least meromorphic power is m. Taking
  m = 2^j for j >= 1 gives unbounded residue denominators in degree four.
  All these degree-four examples have disk mean 2 log R + O(1), with a
  product-dependent error. The construction extends to every nonzero
  rational residue, with leading coefficient half the local degree.
- **Theorem D.** Quadratic Weil factors with integral traces realize the
  Fourier coefficients of any finite real signed measure on the circle
  as residues on a vertical lattice. For each fixed epsilon > 0 the
  traces can be chosen O(p^epsilon). Adding one node to each grid of
  quadratically spaced primes gives a uniform bound on the sum of the
  absolute weights. The Dirichlet series has abscissa of absolute
  convergence exactly one. The logarithmic derivative has characteristic
  O(R log R) and its absolute disk mean grows faster than every power
  of R. One example gives sqrt(2) at alternate sites. Another
  gives rational residues with unbounded denominators in a single product.
- **Proposition E.** At one prime, let f be an integral power series
  with constant term one and positive radius of convergence. If T f'/f
  extends meromorphically to a disk centered at zero of radius greater
  than one, its poles are automatically simple and some positive
  integer power of f is a rational function. The radius threshold is sharp.

## Reproduce v2.0.1

Run from the repository root with Python assertions enabled.

```sh
python -I -B scripts/verify_certificates.py
node .github/check.mjs
```

The first command needs only the Python standard library (3.9 or later).
It uses exact integers and fractions, with outward rounding for interval
arithmetic. The appendix specifies the analytic error bounds.

| Check | Finite coverage |
| --- | --- |
| A and B | 669 primes, Dirichlet convolution through 5000, bad factors, eta quotients, Sturm bounds and signed interval tests |
| A | 12 enclosures using 5120 midpoints and 160 coefficients each |
| B | 121 nonzero Bessel pairs through index 5000, both infinite tails |
| C | 69 denominators, 221 order cases, omitted primes and signed residues |
| D | Weight bounds, polynomial moments through degree 49, transfer to 32 primes, Fourier examples |
| E | Catalan expansion and Gauss congruences through degree 200 |

The second command reruns the certificates, checks the two TeX sources
for equality, checks versions, labels, citations and authorship, and builds both
PDFs with Tectonic. It rejects warnings and bad boxes, compares TeX page
counts with PDF page objects and verifies the ASCII encoding of the tree
outside Git internals. It wraps PDF Flate streams in ASCIIHex, rebuilds
the cross-reference stream and verifies each compressed payload byte for
byte. This step targets the PDF layout of Tectonic 0.17.0.

Tested with Python 3.13, Node.js 24 and Tectonic 0.17.0. Tectonic needs
its standard bundle or a populated cache. The checker sets Fontconfig
to use the bundled TeX fonts on Windows. After editing
`paper/main.tex`, synchronize `paper/tlms-submission.tex` before checking.

## Scope

For the logarithmic disk mean in Theorem C, degree four gives unbounded
denominators along the powers of two. For general m the construction
uses degree 2 rad(m). Under the characteristic bound alone, Theorem D
with constant density gives any nonzero real residue at one in degree
two, or in degree four by squaring the product for half that residue.
The quadratic examples leave open whether a linear absolute disk mean
bound forces rationality.

The paper uses no unpublished preprint as a theorem input. The separate
finite-family argument and quantitative pole count mentioned in the
earlier source review are outside its scope.

The certificates check finite computations under the bounds proved in
the paper. They do not establish publication priority or replace peer
review. Section 1.1 contains the methodology and AI assistance disclosure.
