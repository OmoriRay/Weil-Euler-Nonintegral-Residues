# Euler Products with Integral Weil Factors and Nonintegral Logarithmic Residues

**Preprint v3.0.0** by **omoriray**, sole author responsible for the
mathematics, manuscript and code. Distributed under the [MIT license](LICENSE).

[Paper](paper/main.pdf) | [Submission copy](paper/tlms-submission.pdf) |
[Source](paper/main.tex) | [Submission source](paper/tlms-submission.tex) |
[Certificates](scripts/verify_certificates.py)

## Main result

**A linear absolute disk mean does not force rational residues.**
In arithmetic normalization one can prescribe, for example, residue pi
at s = 1/2 with integral reciprocal quadratic Weil denominators, absolute
convergence for Re s > 1 and no other poles on the line Re s = 1/2.
The logarithmic derivative has characteristic O(R log R) and absolute
disk mean O((log R)/R). Auxiliary poles occur off the selected lines.

The distinction between two prescription problems is essential.

| Pole constraint | Result |
| --- | --- |
| All poles in a finite union of vertical lattices, bounded degrees positive at every sufficiently large prime | The absolute disk mean grows faster than every exponential, even if there are no poles |
| Simple poles prescribed on finitely many lines strictly left of 3/2 | Any locally finite, conjugation-symmetric data are possible in degree two with vanishing mean and auxiliary poles |
| All principal parts prescribed in Re s <= h for fixed 1 <= h < 3/2, no other poles | Any closed discrete, conjugation-symmetric data are possible in degree two without a mean bound |
| Finite pole data on Re s = 3/2, other lines unrestricted | Only simple poles are possible. Minimum degree is the least positive even integer bounding the absolute trigonometric sum of the residues |

The first and third rows are Theorem F. The second is Theorem G.
For finite lists in G the auxiliary poles must themselves escape
every finite union of vertical lattices. Every positive even degree
works by scaling the residues before taking a power.
The fourth row is Theorem H. A conjugate pair of residues 3/2 at heights
1 and -1 on the boundary requires degree four. A constant boundary
residue equal to the degree in absolute value forces another real pole
in [1,3/2). A pole of order at least two gives infinite area locally.

## Other results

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
  O(R log R) and its absolute disk mean grows faster than every
  exponential by Theorem F. One example gives sqrt(2) at alternate sites. Another
  gives rational residues with unbounded denominators in a single product.
- **Proposition E.** At one prime, let f be an integral power series
  with constant term one and positive radius of convergence. If T f'/f
  extends meromorphically to a disk centered at zero of radius greater
  than one, its poles are automatically simple and some positive
  integer power of f is a rational function. The radius threshold is sharp.

For A and C the disk-mean expansion includes the constant term
with error O(1/log R). In particular, for m = 2^j with j >= 1
the mean for F_m is 2 log R - 1 - 2 log(pi/4) + O_m(1/log R).
In B the optimal exponent in the constant-one
bound for |c_n| is 1/2 + log(2)/log(9), attained at n = 9.
The two certified Bessel tails are below 1e-17 and 2.5e-16.
For finite quadratic prescriptions in G with h = 1, the sum of
|a_p| log p through X is O(X). The limsup of this sum divided by X
is at least |1 - r|, where r is the residue of Q at one, taken to
be zero at a regular point.

## Reproduce v3.0.0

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
| B | 5000 coefficient bounds, 121 nonzero Bessel pairs, original and sharper tails |
| C | 69 denominators, 221 order cases, omitted primes and signed residues |
| D | Weight bounds, polynomial moments through degree 49, transfer to 32 primes, Fourier examples |
| E | Catalan expansion and Gauss congruences through degree 200 |
| C, G and H | 65 mean constants including the affine scales, 669 square terms and 1338 trace gaps |
| F | 48 delayed Laurent jets and 16 Gaussian comparisons |
| G | 33 exact cyclotomic blocks over five periods each, feedback signs and contraction |
| H | 169 degree minima, 2804 trace splits in degrees 2 through 8, two moments at 392 primes and 64 saturation cases |

The verifier reports 12 groups and requires all 462 negative mutations
to be caught. Unexpected exceptions and surviving mutations fail the run.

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

Theorem G imposes no functional equation. Its characteristic estimate
assumes O(R log R) prescribed sites in the disk. Theorem H gives
simultaneous control of the interior spectrum separated from the edge
except for a constant saturated boundary sum. It does not classify all
possible extra poles in that case.

The proofs use established mathematical theorems, including prime
distribution estimates. The paper uses no unpublished preprint as
a theorem input. The code uses only the Python standard library.

The certificates check finite computations under the bounds proved in
the paper. They do not establish publication priority or replace peer
review. Section 1.1 contains the methodology and AI assistance disclosure.
