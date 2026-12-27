"""Exact finite certificates for v2.0.1. All interval endpoints are integers."""
from fractions import Fraction as F
from math import comb, factorial, gcd, isqrt, lcm, prod

if not __debug__:
    raise RuntimeError("Run without -O. Assertions are the certificate checks.")

LIMIT = 5000
PRIMES = [p for p in range(2, LIMIT + 1)
          if all(p % j for j in range(2, isqrt(p) + 1))]
CONDUCTORS = {1: 32, 2: 64, 7: 1568, 14: 3136}
N = 100352


def mul(a, b):
    out = [0] * (len(a) + len(b) - 1)
    for i, u in enumerate(a):
        for j, v in enumerate(b):
            out[i + j] += u * v
    return out


def reciprocal(poly, p):
    """Check U(T) = p^g T^(2g) U(1/(pT))."""
    g = len(poly) // 2
    assert len(poly) == 2 * g + 1 and poly[0] == 1
    assert all(poly[g + j] == p**j * poly[g - j] for j in range(g + 1))


def local_data():
    chars = [[1, u, v, u * v] for u in (1, -1) for v in (1, -1)]
    for i, row in enumerate(chars):
        assert all(sum(a * b for a, b in zip(row, col)) == 4 * (i == j)
                   for j, col in enumerate(chars))
    assert 3**2 % 7 == 2 and -7 % 8 == 1
    # Tate's first additive steps on the two minimal source equations.
    for a, f in [(-1, 5), (1, 6)]:
        # (x,y) -> (x+1,y+x) puts the double tangent at y=0.
        a1, a2, a3, a4, a6 = 2, 2, 0, 3 + a, 1 + a
        assert all(t % 2 == 0 for t in (a1, a2, a3, a4, a6))
        b2, b4, b6 = a1**2 + 4 * a2, 2 * a4 + a1 * a3, a3**2 + 4 * a6
        b8 = b2 * a6 - a1 * a3 * a4 + a2 * a3**2 - a4**2
        delta = -b2**2 * b8 - 8 * b4**3 - 27 * b6**2 + 9 * b2 * b4 * b6
        assert delta == -64 * a**3 and (b2**2 - 24 * b4) % 2 == 0
        if a6 % 4:
            components = 1  # II
        else:
            assert b8 % 8 == 4
            components = 2  # III
        assert 6 + 1 - components == f
    for d in (1, 2):
        level = CONDUCTORS[d]
        assert CONDUCTORS[7 * d] == 49 * level
        assert pow(-level, 3, 7) == 6  # chi_{-7}(-level)
    assert prod(CONDUCTORS.values()) == N**2

    coeff = {d: [1] * (LIMIT + 1) for d in CONDUCTORS}
    c = [1] * (LIMIT + 1)
    divisor4 = c[:]
    tau = c[:]
    for p in PRIMES:
        roots = [0] * p
        for x in range(p):
            roots[x * x % p] += 1
        product = [1]
        for d, row in coeff.items():
            good = 2 * d % p != 0
            # Bad factors follow from additive reduction, not singular point counts.
            if good:
                t = p - sum(roots[(x * x - d * d) * x % p] for x in range(p))
                assert t * t <= 4 * p
                if p != 7 and d != 1:
                    twist = d if d < 7 else -d
                    assert t == (roots[twist % p] - 1) * coeff[1][p]
                product = mul(product, [1, -t, p])
            else:
                t = 0
            for n in range(p, LIMIT + 1, p):
                row[n] = t * row[n // p]
                if good and n % (p * p) == 0:
                    row[n] -= p * row[n // (p * p)]
        a = coeff[1][p]
        if p == 2:
            u = [1]
        elif p == 7:
            assert a == coeff[2][p] == 0
            u = [1, 0, p]
        elif roots[2] and roots[-7 % p]:
            u = mul([1, -a, p], [1, -a, p])
        else:
            u = [1, 0, 2 * p - a * a, 0, p * p]
        assert mul(u, u) == product
        reciprocal(u, p)
        for n in range(p, LIMIT + 1, p):
            k = 1
            while n % p**(k + 1) == 0:
                k += 1
            divisor4[n] *= comb(k + 3, 3)
            tau[n] *= k + 1
            c[n] = -sum(u[j] * c[n // p**j] for j in range(1, min(k + 1, len(u))))
    assert len(PRIMES) == 669 and sum(bool(v) for v in c[1:]) == 121
    assert [(r[5], r[17]) for r in coeff.values()] == [(-2, 2), (2, 2), (2, -2), (-2, -2)]
    assert [c[n] for n in (1, 9, 25, 49, 81, 113, 121, 137)] == [1, -6, -6, -7, 27, -28, -22, -44]
    for n in range(1, LIMIT + 1):
        assert c[n]**2 <= n * divisor4[n]**2
        assert 3 * divisor4[n] <= 4 * n if n % 2 else c[n] == 0
        assert all(row[n]**2 <= n * tau[n]**2 for row in coeff.values())
    assert all(abs(c[m * m]) <= m * tau[m] for m in range(1, isqrt(LIMIT) + 1))
    assert all(not c[n] or n in PRIMES or isqrt(n)**2 == n for n in range(1, 1000))
    # Verify F^2 = G again on full Dirichlet coefficients, including mixed indices.
    def convolve(a, b):
        out = [0] * (LIMIT + 1)
        for m in range(1, LIMIT + 1):
            for j in range(1, LIMIT // m + 1):
                out[m * j] += a[m] * b[j]
        return out

    assert convolve(c, c) == convolve(convolve(coeff[1], coeff[2]), convolve(coeff[7], coeff[14]))
    print("PASS A/B: descent matrix, bad-prime data, 669 local squares, coefficients to 5000")
    return coeff, c


def eta_checks(coeff):
    for d, powers in [(1, {4: 2, 8: 2}), (2, {4: -2, 8: 8, 16: -2})]:
        level = CONDUCTORS[d]
        assert sum(powers.values()) == 4
        assert all(level % j == 0 for j in powers)
        assert sum(j * r for j, r in powers.items()) == 24
        assert sum(level // j * r for j, r in powers.items()) == 24
        assert all(powers[level // j] == r for j, r in powers.items())
        assert prod(F(j)**r for j, r in powers.items()) == level**2
        for c in range(1, level + 1):
            if level % c == 0:
                assert sum(F(gcd(c, j)**2 * r, j) for j, r in powers.items()) > 0
        index = level * prod(F(p + 1, p) for p in PRIMES if level % p == 0)
        bound = int(index / 6)
        assert index == 6 * bound and bound == (8 if d == 1 else 16)
        series = [0, 1] + [0] * (bound - 1)
        for j, r in powers.items():
            for step in range(j, bound + 1, j):
                # Multiply by (1-q^step) or divide by it, in place.
                for _ in range(abs(r)):
                    if r > 0:
                        for i in range(bound, step - 1, -1):
                            series[i] -= series[i - step]
                    else:
                        for i in range(step, bound + 1):
                            series[i] += series[i - step]
        assert series[1:] == coeff[d][1:bound + 1]
        assert [(i, v) for i, v in enumerate(series) if v] == (
            [(1, 1), (5, -2)] if d == 1 else [(1, 1), (5, 2), (9, -3), (13, -6)])
    print("PASS A: eta congruences, cusps, Fricke symmetry and both Sturm comparisons")


# [lo/S, hi/S]. Floor lower endpoints and ceil upper endpoints, including negatives.
S = 10**72


class Interval:
    __slots__ = ("lo", "hi")

    def __init__(self, lo, hi):
        assert lo <= hi
        self.lo, self.hi = lo, hi

    def __add__(self, other):
        return Interval(self.lo + other.lo, self.hi + other.hi)

    def __neg__(self):
        return Interval(-self.hi, -self.lo)

    def __sub__(self, other):
        return self + (-other)

    def __mul__(self, other):
        if isinstance(other, int):
            a, b = self.lo * other, self.hi * other
            return Interval(min(a, b), max(a, b))
        a, b = self.lo, self.hi
        c, d = other.lo, other.hi
        if a >= 0 and c >= 0:
            return Interval(a * c // S, -(-b * d // S))
        products = (a * c, a * d, b * c, b * d)
        return Interval(min(products) // S, -(-max(products) // S))

    def __truediv__(self, other):
        if isinstance(other, int):
            assert other > 0
            return Interval(self.lo // other, -(-self.hi // other))
        assert other.lo > 0
        return self * Interval(S**2 // other.hi, -(-S**2 // other.lo))

    def sqrt(self):
        return Interval(isqrt(self.lo * S), isqrt(self.hi * S) + 1)

    def widen(self, units):
        return Interval(self.lo - units, self.hi + units)

    def inside(self, low, high):
        return F(low) * S < self.lo and self.hi < F(high) * S


def exact(x):
    y = F(x) * S
    return Interval(y.numerator // y.denominator, -(-y.numerator // y.denominator))


ONE = exact(1)
ZERO = exact(0)


def exp(x):
    z = x / 512
    assert z.inside(-1, 1)
    value = ONE
    for k in range(56, 0, -1):
        value = ONE + value * z / k
    value = value.widen(1)  # e/57! < 1/S
    for _ in range(9):
        value = value * value
    return value


def log_unit(x):
    assert S <= x.lo <= x.hi <= 2 * S
    z = (x - ONE) / (x + ONE)
    square = z * z
    value = ZERO
    for j in range(79, -1, -1):
        value = value * square + ONE / (2 * j + 1)
    return (value * z * 2).widen(1)


LOG2 = log_unit(exact(2))


def log(x):
    k = 0
    while x.lo < S:
        x = x * 2
        k -= 1
    while x.hi > 2 * S:
        x = x / 2
        k += 1
    return log_unit(x) + LOG2 * k


def atan_inv(n):
    return sum(F((-1)**i, (2 * i + 1) * n**(2 * i + 1)) for i in range(80))


def constants():
    assert 3 * S < factorial(57) and 3 * S < 3**161
    assert 20 * S < 161 * 5**161
    pi = exact(16 * atan_inv(5) - 4 * atan_inv(239)).widen(1)
    bernoulli = [F(1)]
    for j in range(1, 43):
        bernoulli.append(-sum(comb(j + 1, k) * v for k, v in enumerate(bernoulli)) / (j + 1))
    assert abs(bernoulli[42]) * S < 42 * 1000**42
    h = sum(F(1, j) for j in range(1, 1001)) - F(1, 2000)
    h += sum(bernoulli[j] / (j * 1000**j) for j in range(2, 41, 2))
    gamma = (exact(h) - log(exact(1000))).widen(1)
    assert pi.inside("3.14159265358979", "3.14159265358980")
    assert gamma.inside(".57721566490153", ".57721566490154")
    return pi, gamma


def trig(x, odd):
    assert x.inside(-7, 7)
    term = x if odd else ONE
    value = term
    square = x * x
    for j in range(2 + odd, 82 + odd, 2):
        term = -term * square / (j * (j - 1))
        value = value + term
    return value.widen(-(-S * 7**82 // factorial(82)))


def horner(coeff, r):
    # Outward Horner evaluation at positive r, retaining signs at both endpoints.
    assert r.lo > 0
    a = b = 0
    for t in reversed(coeff):
        a = (a + t) * (r.lo if a + t >= 0 else r.hi) // S
        b = -((-(b + t)) * (r.hi if b + t >= 0 else r.lo) // S)
    return Interval(a, b)


def rounding_checks():
    # Compare signed endpoint operations with exact rational extrema.
    units = (-2 * S - 1, -S // 3, -1, 0, 1, S // 7, S + 1)
    spans = [Interval(x, y) for x in units for y in units if x <= y]
    for x in spans:
        for y in spans:
            endpoints = [(a, b) for a in (x.lo, x.hi) for b in (y.lo, y.hi)]
            products = [a * b for a, b in endpoints]
            z = x * y
            assert z.lo * S <= min(products) < (z.lo + 1) * S
            assert (z.hi - 1) * S < max(products) <= z.hi * S
            if y.lo > 0:
                q = x / y
                assert all(q.lo * b <= a * S <= q.hi * b for a, b in endpoints)
        if x.lo >= 0:
            y = x.sqrt()
            assert y.lo**2 <= x.lo * S < (y.lo + 1)**2
            assert (y.hi - 1)**2 <= x.hi * S < y.hi**2
    r = Interval(S // 3, 2 * S // 3)
    for terms in ((-1, 2), (1, -2), (3, -8, 4, -1)):
        y = horner([a * S for a in terms], r)
        for t in (F(r.lo, S), F(1, 2), F(r.hi, S)):
            assert y.lo <= S * sum(a * t**j for j, a in enumerate(terms, 1)) <= y.hi
    print("PASS A/B: signed interval extrema, square roots and sign-changing Horner sums")


def critical_line(coeff, pi):
    base = exact(".11")
    mid = exact(5 * 192) / (base * base * (24 * 1024**2))
    tail_n = exact(4) / base * exp(-base * 161) / (ONE - exp(-base))
    tail_x = exact(4) / base * exp(-base * 148) / (ONE - exp(-base * 148))
    assert exp(exact(5)).lo > 148 * S
    assert mid.inside(0, ".003153")
    assert tail_n.inside(0, "7.11e-6") and tail_x.inside(0, "3.10e-6")
    rounding = exact("0.0000005")
    assert (mid + tail_n + tail_x + rounding).inside(0, ".0032")
    extra = exact(5) + ONE / (base * 148)
    assert extra.inside(5, "5.07")
    assert (mid * 6 + tail_n * 5 + tail_x * extra + rounding).inside(0, ".019")
    assert (exact(".08") / (base * base)).inside(0, "6.62")
    display = {
        1: "0.590170 0.377803 0.375244",
        2: "1.180341 0.587504 0.580975",
        7: "18.667883 4.762483 4.656309",
        14: "26.658474 0.034618 -0.137521",
    }
    sums = {d: [ZERO] * 3 for d in coeff}
    scales = {d: pi * 2 / exact(level).sqrt() for d, level in CONDUCTORS.items()}
    rows = {d: [v * S for v in row[1:161]] for d, row in coeff.items()}
    for j in range(5120):
        u = exact(2 * j + 1) / 2048
        x = exp(u)
        for odd, pair in enumerate(((1, 2), (7, 14))):
            weights = [u if odd else ONE, trig(u * 136 / 100, odd), trig(u * 137 / 100, odd)]
            for d in pair:
                r = exp(-scales[d] * x)
                y = horner(rows[d], r) * x * 2
                sums[d] = [v + y * z for v, z in zip(sums[d], weights)]
    err = F(".0032")
    orders = []
    for d, values in sums.items():
        shown = list(map(F, display[d].split()))
        for value, t in zip(values, shown):
            assert (value / 1024).inside(t - F(1, 2000000), t + F(1, 2000000))
        center, left, right = shown
        q = scales[d]
        assert q.lo > base.hi and center > F(".019")
        orders.append(int(d in (7, 14)))
        if d != 14:
            assert (exact(".04") / (q * q)).inside(0, min(left, right) - err)
        else:
            assert left > err and right < -err
            assert (right - left + 2 * err) * 100 < F("-16.57") < F("-6.62")
    assert F(sum(orders), 2) == 1
    changes = sum(v[1].lo > 0 > v[2].hi for v in sums.values())
    assert F(changes, 2) == F(1, 2)
    print("PASS A: 12 midpoint enclosures, central orders 0,0,1,1 and one simple zero (1.36,1.37)")


def bessel(c, pi, gamma):
    scale = pi * 4 / exact(N).sqrt().sqrt()
    base = exact(".7059")
    assert scale.inside(".7059", ".7062")
    assert (pi / (base * 2)).sqrt().inside(0, "1.5")
    assert 10 * 202**2 * 25**402 * 10**180 < factorial(201)**2
    assert 50 * 625 * 203**2 < 202**4
    harmonic = [ZERO]
    for j in range(1, 201):
        harmonic.append(harmonic[-1] + ONE / j)
    f = g = ZERO
    for n in range(1, LIMIT + 1):
        if not c[n]:
            continue
        x = scale * exact(n).sqrt()
        assert x.inside(".7", 50)
        square = x * x / 4
        b = ONE
        offset = LOG2 - log(x) - gamma
        assert offset.inside(-6, 6)
        k0 = deriv = ZERO
        for j, h in enumerate(harmonic):
            if j:
                b = b * square / (j * j)
            term = offset + h
            k0 = k0 + b * term
            deriv = deriv + b * (term * (j + 1) - ONE / 2)
        f = f + k0.widen(1) * c[n]
        g = g + deriv.widen(1) * c[n]
    assert f.inside("-.070902510365263", "-.070902510365261")
    assert g.inside(".611296123046817", ".611296123046819")

    root = exact(LIMIT + 1).sqrt()
    assert (exact(2) * (scale / 2 + exact(3) / (root * 16))).inside(0, ".72")

    def tail(power, constant):
        # a = power/4 in the integral comparison.
        delta = base - exact(power + 2) / (root * 2)
        assert delta.lo > 0
        value = exact(constant) * exp(-base * root) * (ONE + root * 2 / delta)
        for _ in range(power):
            value = value * root.sqrt()
        return value

    tf, tg = tail(5, 2), tail(7, ".72")
    assert tf.inside(0, "4e-15") and tg.inside(0, "1e-13")
    assert f.widen(tf.hi).inside("-.07090251036527", "-.07090251036525")
    assert g.widen(tg.hi).inside(".6112961230467", ".6112961230470")
    print("PASS B: 121 pairs, Bessel series and both infinite tails; both reflection signs excluded")


def binomial_factor(step, value, power):
    poly = [0] * (step * power + 1)
    for j in range(power + 1):
        poly[step * j] = comb(power, j) * value**j
    return poly


def character_products():
    # For each elementary component, a nonzero vector has equally many
    # character values of each exponent. Combine the coprime orders by CRT.
    cases = 0
    for m in list(range(1, 65)) + [81, 128, 625, 1024, 2**20]:
        remaining = m
        group_order = radical = 1
        orders = {1}
        moduli = set()
        for ell in PRIMES:
            if remaining % ell:
                continue
            radical *= ell
            rank = 1
            while remaining % ell == 0:
                remaining //= ell
                rank += 1
            group_order *= ell**rank
            orders |= {f * ell for f in orders}
            for _ in range(rank):
                modulus = next(q for q in PRIMES if q % ell == 1 and q not in moduli)
                moduli.add(modulus)
                assert len({pow(a, ell, modulus) for a in range(1, modulus)}) * ell == modulus - 1
        assert remaining == 1 and group_order == m * radical
        assert orders == {f for f in range(1, radical + 1) if radical % f == 0}
        for f in sorted(orders):
            # x = p T^2. Verify (1-x^f)(1+x^f)=1-x^(2f) before powering.
            p = next(q for q in PRIMES if q not in moduli)
            plus = binomial_factor(2 * f, p**f, 1)
            minus = binomial_factor(2 * f, -(p**f), 1)
            assert mul(plus, minus) == binomial_factor(4 * f, -(p**(2 * f)), 1)
            k = group_order // (m * f)
            assert k * f * m == group_order
            poly = binomial_factor(2 * f, p**f, k)
            assert len(poly) == 2 * radical + 1
            reciprocal(poly, p)
            reciprocal(mul(poly, [1, 0, -2 * p, 0, p * p]), p)
            cases += 1
        # Also f=1 at every omitted prime. Compare all possible power divisors.
        for p in moduli:
            reciprocal(binomial_factor(2, p, radical), p)
        for a in range(1, group_order + 1) if m <= 64 else (m, 2 * m):
            assert all(group_order % (a * f) == 0 for f in orders) == (m % a == 0)
        for numerator in (-2 * m - 1, -1, 1, m + 1):
            shift = max(0, -numerator // (2 * m) + 1)
            exponent = numerator + 2 * shift * m
            residue = F(exponent, m) - 2 * shift
            assert exponent > 0 and residue == F(numerator, m)
            assert residue.denominator == m // gcd(numerator, m)
    assert cases == 221
    print(f"PASS C: 69 denominators, {cases} order cases, bad factors and signed residues")


def cardinal(nodes, x):
    return [prod(F(x - z, y - z) for z in nodes if z != y) for y in nodes]


def power_sum(trace, p, k):
    a, b = 2, trace
    for _ in range(k):
        a, b = b, trace * b - p * a
    return a


def transfer_checks():
    # Square-spaced cardinal bounds, including evaluation between integers.
    for d in (1, 2, 10, 20, 50):
        squares = [j * j for j in range(1, d)]
        size = d - 1
        for j, w in enumerate(cardinal(squares, 0), 1):
            assert abs(w) == F(2 * factorial(size)**2, factorial(size - j) * factorial(size + j))
        for offset in (0, 1, F(1, 2)):
            # Work in units h/4 and test both endpoints of the extra interval.
            for first in (1, 2):
                nodes = [first] + [4 * x + (i % 2) for i, x in enumerate(squares)]
                weights = cardinal(nodes, offset)
                assert abs(weights[0]) < 8 and sum(map(abs, weights)) <= 48
                assert all(j * j * abs(w) <= 16 for j, w in enumerate(weights[1:], 1))
                for k in range(d):
                    assert sum(w * p**k for p, w in zip(nodes, weights)) == offset**k
    # A finite block with the prescribed d,h,M. This does not assume any
    # effective threshold in the prime number theorem in short intervals.
    n, h, d, count = 2**16, 2**12, 2, 16
    assert h**4 == n**3 and d**16 == n
    assert (100 * count)**3 <= n**2 < (100 * (count + 1))**3
    columns = []
    for j in range(d):
        left = n + (j * j * h if j else h // 4)
        primes = [p for p in range(left, left + h // 4 + 1)
                  if all(p % q for q in PRIMES if q * q <= p)]
        assert len(primes) >= count and left + h // 4 < LIMIT**2
        columns.append(primes[:count])
    weights = {}
    for nodes in zip(*columns):
        for p, w in zip(nodes, cardinal(nodes, n)):
            weights[p] = w / count
    assert len(weights) == count * d and max(map(abs, weights.values())) < F(16, count)
    assert sum(map(abs, weights.values())) <= 48
    assert sum(weights.values()) == 1 and sum(p * w for p, w in weights.items()) == n
    # One atom at u=8 of mass 1/37, a_2=0. At each recipient test nearest
    # rounding, cancellation, the Weil inequality and the formal log series.
    target = -F(n, 8 * 37)
    source = F(power_sum(0, 2, 16), 16)
    assert source == 32
    for p, w in weights.items():
        incoming = (target - source) * w
        trace = (incoming + F(1, 2)) // 1
        error = incoming - trace
        assert -F(1, 2) <= error < F(1, 2) and error - incoming == -trace
        assert trace**2 < 4 * p
        reciprocal([1, -trace, p], p)
        # -T U'/U has coefficient alpha^k+beta^k.
        seq = [0] + [power_sum(trace, p, k) for k in range(1, 13)]
        assert mul(seq, [1, -trace, p])[:13] == [0, trace, -2 * p] + [0] * 10
    print("PASS D: augmented grids, weight bounds, moments through degree 49, transfer to 32 primes")


def residues():
    # A Fourier monomial of frequency j contributes exactly at k=j.
    # Pairs store the rational and sqrt(2) coordinates separately.
    for cutoff in (1, 7, 64):
        modes = [(j, F(1, abs(j))) for j in range(-cutoff, cutoff + 1) if j]
        period = 1
        for k in range(-cutoff - 1, cutoff + 2):
            r = sum((a for j, a in modes if j - k == 0), F(0))
            if 0 < abs(k) <= cutoff:
                assert r == F(1, abs(k))
                period = lcm(period, r.denominator)
            else:
                assert not r
            odd_atom = (F(0), F(1 - (-1)**(k % 2), 2))
            assert odd_atom == (0, k % 2)
        assert all(period % j == 0 for j in range(1, cutoff + 1))
        assert period >= cutoff
    # Single-prime Catalan expansion and the first Gauss congruences.
    poly = [1]
    for j in range(1, 101):
        a, rem = divmod(comb(2 * j - 2, j - 1), j)
        assert not rem
        poly.extend([0, 2 * (-1)**(j - 1) * a])
    assert mul(poly, poly)[:201] == [1, 0, 4] + [0] * 198
    u = [0] * 201
    for j in range(2, 201, 2):
        u[j] = 4 * (j == 2) - 4 * u[j - 2]
    assert mul(u, poly)[:201] == [j * a for j, a in enumerate(poly)]
    for p in PRIMES:
        for m in range(1, 200 // p + 1):
            assert (u[m * p] - u[m]) % p == 0
    print("PASS D/E: Fourier modes, irrational atom, Catalan and Gauss identities")


if __name__ == "__main__":
    coefficients, root = local_data()
    eta_checks(coefficients)
    rounding_checks()
    pi_interval, gamma_interval = constants()
    critical_line(coefficients, pi_interval)
    bessel(root, pi_interval, gamma_interval)
    character_products()
    transfer_checks()
    residues()
    print("PASS v2.0.1: all finite certificates (integer and rational arithmetic)")
