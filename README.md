# Euler Products with Integral Weil Factors and Nonintegral Logarithmic Residues

**Preprint v5.0.0** by **omoriray**, sole author responsible for the
mathematics, manuscript and code. Distributed under the [MIT license](LICENSE).

[Paper](paper/main.pdf) | [Submission copy](paper/tlms-submission.pdf) |
[Source](paper/main.tex) | [Submission source](paper/tlms-submission.tex) |
[Certificates](scripts/verify_certificates.py)

## Results

Question 1.1 asks whether a linear absolute disk mean and characteristic
O(R log R) force rational residues for the meromorphic logarithmic
derivative Q of a product with integral reciprocal Weil denominators.
The answer is negative even with an inverse-radius mean.

| Theorem | Result |
| --- | --- |
| A | Arbitrary locally finite symmetric simple pole data on finitely many lines left of 3/2, allowing auxiliary poles. In degree two R A_R(Q) tends to C_Q >= 4^(1-h)/pi for 1 <= h < 3/2. |
| B | For each m >= 2, degree two realizes residue 1/m at one with all other residues integral. The least meromorphic power is m, the mean has order 1/R and T(R,Q) is O_m(R log R). |
| C | For locally finite absolutely summable symmetric boundary spectra the least degree is the least positive even D at least the supremum norm of the Fourier sum. Constant saturation forces another real pole in [1,3/2). |
| D | A common transfer prescribes discrete interior principal parts. A vertical lattice admits Fourier residues with T(R,Q) = O(R log R). Confinement to finitely many lattices forces superexponential disk mean for bounded degrees positive at all large primes. |
| E | Character functional equations give unbounded denominators m = 2^j in degree four with mean 2 log R - 1 - 2 log(pi/4) + O_m(1/log R). |
| F | A fourfold is a square over every completion. Its central order is two and it has a certified simple zero at 1 + it, 1.36 < t < 1.37. |
| G | Sixteen nonzero Bessel terms through 400 exclude both reflection signs independently. The appendix gives the 5000-term cross-check. |
| H | Joint residues of normalized symmetric powers under sparse changes of a common integral trace. A logarithmic deficit removes exactly the moment vectors that cannot carry an atom at zero. |

The appendix also treats the single-prime contrast using Minton's criterion.
The nonlinear construction in B uses paired negative real poles of
residues +1 and -1 so the initial Laplace density vanishes at zero.

## Theorem H

The new section passed an independent AI review and finite certificate checks.
External peer review remains outstanding.

For fixed $d$
and $c>0$, change zero traces on a prime set of counting function
$N(x)\sim c\sqrt{x}/\log x$. Use the new minus old **negative**
logarithmic derivatives in symmetric powers $1,\ldots,d$, with the
quadratic roots divided by $\sqrt p$. Put
$V_k(t)=U_k(t/2)-U_k(0)$ and $K=\operatorname{conv}V([-2,2])$.

* Every prescribed support gives the full body $(c/2)K$ for real
  Abel limits at $1/2$.
* A support chosen by cubic blocks realizes that whole body as
  residues. On the specified support with a logarithmic deficit,
  the residue set is exactly $(c/2)\bigcup_{0\le\lambda<1}\lambda K$.
* The truncated Hausdorff matrices test membership in $K$. For the
  deficient support their ranges must also contain the first coordinate
  vector. Singular matrices can pass. For example, equal mass at 0 and
  2 passes in degree three.

The cubic-block constructions continue the derivative differences to $\Re s>1/3$
with at most a simple pole at $1/2$. They give no continuation claim
for the individual products and require no geometric realization.

## Reproduce v5.0.0

Run from the repository root with Python assertions enabled.

```sh
python -B -X utf8 scripts/verify_certificates.py
node .github/check.mjs
```

The first command needs only the Python standard library (3.9 or later).
It uses exact integers and fractions, with outward rounding for interval
arithmetic. The appendix specifies the analytic error bounds.

| Check | Finite coverage |
| --- | --- |
| A | 33 cyclotomic blocks over five periods, feedback signs and linear contraction |
| B | Nonlinear contraction and six rational series comparisons through order 72 |
| C | 169 degree minima, 2804 trace splits, two moments at 392 primes and 64 saturation cases |
| D | Exact grid maximum, moments through degree 49, 32 recipients, Fourier examples, 48 Laurent jets and 16 Gaussian comparisons |
| E | 69 denominators, 221 order cases, omitted primes and signed residues |
| F and G | 669 primes, convolution through 5000, bad factors, eta quotients, Sturm bounds and signed interval tests |
| F | 12 enclosures using 5120 midpoints and 160 coefficients each |
| G | 16 pairs through 400, 121 through 5000, coefficient bounds and both tail estimates |
| A, C and E | 65 mean constants, 669 square terms and 1338 trace gaps |
| H | 496 exact moment and origin-atom tests in degrees 1 through 8, four invalid sequences and 11373 nonzero trace choices |
| Appendix | Catalan expansion and Gauss congruences through degree 200 |

The verifier reports 15 groups and requires all 965 negative mutations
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

A--D impose no functional equation. In A the characteristic estimate
assumes O(R log R) prescribed sites in the disk. Theorem C gives
simultaneous control of the interior spectrum separated from the edge
except for a constant saturated boundary sum. It does not classify all
possible extra poles in that case.

E reflects the completed character factors at two different arguments.
A single automorphic functional equation for the product is not asserted.
The proofs use established mathematical theorems, including prime
distribution estimates. The paper uses no unpublished preprint as
a theorem input. The code uses only the Python standard library.

The certificates check finite computations under the bounds proved in
the paper. They do not establish publication priority or replace peer
review. Section 1.1 contains the methodology and AI assistance disclosure.
