"""Exact finite certificates for v5.0.0. All interval endpoints are integers."""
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
    assert [p for p in PRIMES if p < 81 and p % 8 == 1] == [17, 41, 73]
    assert all(pow(p, 3, 7) == 6 for p in (17, 41, 73))
    # A power-of-two envelope 2^j costs at least 9^j in the index.
    exponents = [0] * (LIMIT + 1)
    for p in PRIMES:
        even = p in (2, 7) or not (coeff[1][p] and p % 8 == 1 and pow(p, 3, 7) == 1)
        if not even:
            assert p >= 81
        for n in range(p, LIMIT + 1, p):
            k = 1
            while n % p**(k + 1) == 0:
                k += 1
            if even and k % 2:
                assert not c[n]
            exponents[n] += k // 2 if even else 2 * k
    for n in range(1, LIMIT + 1):
        if c[n]:
            j = exponents[n]
            assert n >= 9**j and c[n]**2 <= n * 4**j
    assert exponents[9] == 1 and c[9]**2 == 9 * 4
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
    print("PASS F/G: descent matrix, bad-prime data, 669 local squares, coefficients to 5000")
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
    print("PASS F: eta congruences, cusps, Fricke symmetry and both Sturm comparisons")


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
    print("PASS F/G: signed interval extrema, square roots and sign-changing Horner sums")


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
    print("PASS F: 12 midpoint enclosures, central orders 0,0,1,1 and one simple zero (1.36,1.37)")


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
        if n == 361:
            short_f, short_g = f, g
    assert [(i, c[i]) for i in range(1, 401) if c[i]] == [
        (1, 1), (9, -6), (25, -6), (49, -7), (81, 27), (113, -28), (121, -22),
        (137, -44), (169, 10), (193, -28), (225, 36), (233, 52), (281, 20),
        (289, -30), (337, 36), (361, -38)]
    assert c[457] == 84 and (2 * abs(c[457]))**12 > 3**12 * 457**7
    assert f.inside("-.070902510365263", "-.070902510365261")
    assert g.inside(".611296123046817", ".611296123046819")

    root = exact(LIMIT + 1).sqrt()
    assert 2**3 < 9 and F(5, 6) - F(1, 4) == F(7, 12)
    assert (exact(2) * (scale / 2 + exact(3) / (root * 16))).inside(0, ".72")

    def bounds(u, first, second):
        root = exact(u).sqrt()
        # Bracket u^(1/12) once for both pairs of majorants.
        lo, hi = S, 3 * S
        target = u * S**12
        while hi - lo > 1:
            mid = (lo + hi) // 2
            if mid**12 <= target:
                lo = mid
            else:
                hi = mid
        assert lo**12 <= target < hi**12

        def tail(a, constant):
            delta = base - exact(2 * a + 1) / root
            assert delta.lo > 0
            value = exact(constant) * exp(-base * root) * (ONE + root * 2 / delta)
            power = a * 12
            assert power.denominator == 1
            for _ in range(power.numerator):
                value = value * Interval(lo, hi)
            return value

        return tail(*first), tail(*second)

    u = 401
    assert (exact("1.5") * (scale / 2 + exact(3) / (exact(u).sqrt() * 16))).inside(".54", ".55")
    tf, tg = bounds(u, (F(7, 12), "1.5"), (F(13, 12), ".55"))
    assert short_f.inside("-.070912128726375", "-.070912128726373")
    assert short_g.inside(".611359871262731", ".611359871262733")
    assert tf.inside(0, ".002444074") and tg.inside(0, ".019557574")
    assert short_f.widen(tf.hi).inside("-.073357", "-.068468")
    assert short_g.widen(tg.hi).inside(".591802", ".630918")
    print("PASS G: 16 pairs through 400, corrected tails from 401 and both sign intervals")

    tf, tg = bounds(LIMIT + 1, (F(5, 4), 2), (F(7, 4), ".72"))
    assert tf.inside(0, "4e-15") and tg.inside(0, "1e-13")
    assert f.widen(tf.hi).inside("-.07090251036527", "-.07090251036525")
    assert g.widen(tg.hi).inside(".6112961230467", ".6112961230470")
    assert (exact("1.5") * (scale / 2 + exact(3) / (root * 16))).inside(0, ".54")

    tf, tg = bounds(LIMIT + 1, (F(7, 12), "1.5"), (F(13, 12), ".54"))
    assert tf.inside(0, "1e-17") and tg.inside(0, "2.5e-16")
    assert f.inside("-.070902510365261929", "-.070902510365261927")
    assert g.inside(".611296123046817764", ".611296123046817766")
    assert f.widen(tf.hi).inside("-.07090251036526194", "-.07090251036526191")
    assert g.widen(tg.hi).inside(".6112961230468175", ".6112961230468181")
    print("PASS G: 121 pairs, 5000 coefficient bounds, original and improved tails, both signs")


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
    print(f"PASS E: 69 denominators, {cases} order cases, bad factors and signed residues")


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
    assert len(weights) == count * d and max(map(abs, weights.values())) == F(1431, 16480) < F(16, count)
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
        # Direct transfer for Q. The source is -log(n) times the log-series error.
        incoming_q = log(exact(n)) * (-incoming.numerator) / incoming.denominator
        log_p = log(exact(p))
        quotient = -incoming_q / log_p
        rounded = (quotient.lo + S // 2) // S
        assert quotient.hi < rounded * S + S // 2 and rounded**2 < 4 * p
        residual = incoming_q + log_p * rounded
        assert 2 * max(-residual.lo, residual.hi) <= log_p.lo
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
    print("PASS D/Appendix: Fourier modes, irrational atom, Catalan and Gauss identities")


def rejected(check, *args):
    """Only a failed certificate assertion counts as detecting a mutation."""
    try:
        check(*args)
    except AssertionError:
        return 1
    raise AssertionError(f"Mutation survived {check.__name__}")


def asymptotic_identities():
    def mean_constant(conductor, omitted, correction, claimed):
        # exp(c/r) / pi^2. The two affine arguments have slopes 4 and 2.
        primitive = F(2, conductor * omitted)
        quotient = (primitive / 4)**4 / (primitive / 2)**2
        assert quotient * correction**2 == claimed**2 and claimed > 0

    def square_term(p, trace, weight):
        assert weight == 2 * p - trace**2

    def saturation_gap(p, trace, degree):
        # Distance of D sqrt(p) from the closest integer is strictly positive.
        assert trace**2 < degree**2 * p
        k = isqrt(degree**2 * p)
        assert k**2 < degree**2 * p < (k + 1)**2

    mutations = 0
    modulus = prod(PRIMES[:6])
    for mask in range(64):
        conductor = prod(p for j, p in enumerate(PRIMES[:6]) if mask >> j & 1)
        omitted = modulus // conductor
        mean_constant(conductor, omitted, modulus, F(1, 4))
        mutations += rejected(mean_constant, conductor, omitted * 2, modulus, F(1, 4))
    # The conductor-one case already detects the erroneous log(pi/2).
    mean_constant(1, 1, 1, F(1, 4))
    mutations += rejected(mean_constant, 1, 1, 1, F(1, 2))
    for p in PRIMES:
        for degree in (2, 4):
            trace = (degree // 2) * isqrt(4 * p)
            saturation_gap(p, trace, degree)
        a = isqrt(4 * p)
        square_term(p, a, -power_sum(a, p, 2))
    for p in PRIMES[:16]:
        mutations += rejected(square_term, p, 0, -2 * p)
        mutations += rejected(saturation_gap, p, isqrt(4 * p) + 1, 2)
    print(f"PASS E/A/C: 65 mean constants, 669 square terms, 1338 trace gaps, {mutations} mutations caught")
    return mutations


def principal_parts():
    def verify_jet(series, jet, order):
        assert mul(series, jet)[:order] == [1] + [0] * (order - 1)

    cases = mutations = 0
    for order in range(1, 13):
        uniform = [F((-1)**j * (2**(j + 1) - 1), factorial(j + 1)) for j in range(order)]
        for delay in (1, 2, 17, 128):
            series = [1]
            for _ in range(delay):
                series = mul(series, uniform)[:order]
            jet = [1]
            for i in range(1, order):
                jet.append(-sum(series[k] * jet[i - k] for k in range(1, i + 1)))
            verify_jet(series, jet, order)
            mutations += rejected(verify_jet, series, jet[:-1] + [jet[-1] + 1], order)
            cases += 1

    def rectangle(a, frequency, bound):
        # Horizontal endpoints and the midpoint of the left side.
        right = bound - F(a, 4)
        left = bound - F(frequency, 2)
        assert max(right, left, left + F(a, 4)) < -1

    for b in range(1, 17):
        a = 4 * (b + 2)
        rectangle(a, 2 * (b + a + 2), b)
        mutations += rejected(rectangle, 4 * b, 2 * (b + a + 2), b)
    print(f"PASS D: {cases} delayed Laurent jets, 16 Gaussian bounds, {mutations} mutations caught")
    return mutations


# Integer coordinates in Z[z]/(z^24-z^12+1), z a primitive 72nd root.
def cyclotomic(values):
    values = list(values) + [0] * max(0, 24 - len(values))
    for i in range(len(values) - 1, 23, -1):
        values[i - 12] += values[i]
        values[i - 24] -= values[i]
    return tuple(values[:24])


def phase(j):
    return cyclotomic([0] * (j % 72) + [1])


def rotate(value, j):
    return cyclotomic([0] * (j % 72) + list(value))


def combine(a, b, sign=1):
    return tuple(x + sign * y for x, y in zip(a, b))


def periodic_blocks():
    zero = cyclotomic([])
    unit = phase(0)
    assert rotate(unit, 36) == tuple(-v for v in unit)
    assert len({phase(i) for i in range(72)}) == 72

    def evaluate(block, k):
        result = zero
        for j, weight in block.items():
            result = combine(result, rotate(weight, k * j))
        return result

    def verify_modes(block, cutoff):
        assert all(evaluate(block, k) == zero for k in range(-cutoff, cutoff + 1))
        assert evaluate(block, cutoff + 1) != zero

    def verify_feedback(source, correction, scheduled):
        # In e^(-at) units, periods repeat without a multiplier.
        residual = dict(source)
        for i, v in scheduled.items():
            residual[i] = combine(residual.get(i, zero), v)
        for j in range(72 * 5):
            assert combine(residual.get(j, zero), residual.get(j - 72, zero), -1) == (
                combine(source.get(j, zero), correction.get(j, zero)))

    cases = mutations = 0
    for cutoff in (1, 2, 3):
        # P(X) = product (X-z^k), constant term -1.
        polynomial = [unit]
        for k in range(-cutoff, cutoff + 1):
            old = polynomial
            polynomial = [zero] + old
            for j, w in enumerate(old):
                polynomial[j] = combine(polynomial[j], rotate(w, k), -1)
        assert polynomial[0] == tuple(-a for a in unit)
        for start in range(6, 17):
            source = {start: unit, start + 1: tuple(-2 * x for x in unit)}
            block = dict(source)
            # Eliminate the early powers by multiples of P. Only [18,24] remains.
            for i in range(start, 18):
                w = block.pop(i)
                for j, v in enumerate(polynomial[1:], 1):
                    block[i + j] = combine(block.get(i + j, zero), cyclotomic(mul(v, w)))
            correction = {j: tuple(-a for a in w) for j, w in block.items()}
            assert min(correction) == 18 and max(correction) == 18 + 2 * cutoff <= 24
            combined = {**source, **correction}
            verify_modes(combined, cutoff)
            for value in correction.values():
                conjugate = tuple(sum(value[j] * phase(-j)[k] for j in range(24))
                                  for k in range(24))
                assert value == conjugate
            damaged = dict(combined)
            damaged[18] = combine(damaged[18], unit)
            mutations += rejected(verify_modes, damaged, cutoff)
            scheduled = dict(correction)
            for m in range(1, 5):
                scheduled.update({72 * m + i: w for i, w in combined.items()})
            verify_feedback(source, correction, scheduled)
            scheduled[72 + start] = tuple(-a for a in unit)
            mutations += rejected(verify_feedback, source, correction, scheduled)
            cases += 1

    def contraction(period):
        assert 584 * 4 * S < (exp(exact(period)) - ONE).lo
        for m in range(1, 101):
            assert 2 * (m * period + 1) - (m * period + 4) > 1

    contraction(12)
    mutations += rejected(contraction, 7)
    print(f"PASS A: {cases} cyclotomic blocks, five periods each, contraction, {mutations} mutations caught")
    return mutations


def nonlinear_feedback():
    z = F(S, exp(exact(12)).lo)
    theta = F(1, 10**6)
    assert 584 * z / (1 - z) < F(1, 4)
    gap = 1 - z - theta
    kappa = 876 * (4 * (1 / gap - 1) + 12 * z / gap**2)
    assert kappa < F(89622382059, 10**12) < F(1, 4)
    # A = J log(1+U/J) by convolution. V is X times its derivative
    # (Euler operator) computed independently by formal division.
    for L in [2, 3, 4]:
        for start in [True, False]:
            N, J, b = 72, 101, 12 * L
            D, B, A, U, V = ([F(0)] * (N + 1) for _ in range(5))
            if start:
                for i in range(1, L):
                    D[i] = F((-1) ** i, i + 1)
                    B[i] = (D[i] + sum((D[k] * B[i - k] for k in range(1, i)), F(0)) / J) / i
            else:
                D[L], D[L + 1], D[2 * L + 1] = map(F, [2, -3, 1])
                B = [x / i if i else F(0) for i, x in enumerate(D)]
                B[3 * L + 1] = F(1, 17)
            P = [F(1)] + [F(0)] * N
            for n in range(1, N + 1):
                P = [sum((B[j] * P[i - j] for j in range(1, i + 1) if B[j]), F(0)) for i in range(N + 1)]
                if not any(P):
                    break
                for r in range(N // b + 1):
                    c = F((-1) ** (n - 1) * comb(n + r - 1, r), n * J ** (n - 1) * 31 ** r)
                    for i in range(r * b, N + 1):
                        A[i] += c * P[i - r * b]
            for i in range(1, N + 1):
                U[i] = B[i] + (U[i - b] / 31 if i >= b else 0)
                V[i] = i * U[i] - sum((V[k] * U[i - k] for k in range(1, i)), F(0)) / J
                assert V[i] == i * A[i]
            j = L if start else 2 * L
            assert V[:j] == D[:j] and V[j] != D[j]
    print("PASS A/B: both contractions below 1/4, 6 rational models through order 72")


def boundary():
    # Include both capacity endpoints and negative totals with nonzero remainder.
    splits = 0
    for p in PRIMES[:16]:
        limit = isqrt(4 * p)
        for g in range(1, 5):
            for total in range(-g * limit, g * limit + 1):
                q, r = divmod(total, g)
                traces = [q + 1] * r + [q] * (g - r)
                assert sum(traces) == total and all(t * t <= 4 * p for t in traces)
                poly = [1]
                for t in traces:
                    poly = mul(poly, [1, -t, p])
                reciprocal(poly, p)
                assert len(poly) == 2 * g + 1 and poly[1] == -total
                splits += 1

    assert splits == 2804

    def verify_degree(constant, cosine, degree):
        # Both endpoint values of constant + cosine*cos(t) occur.
        maximum = max(abs(constant - cosine), abs(constant + cosine))
        assert degree > 0 and degree % 2 == 0 and maximum <= degree
        assert degree == 2 or maximum > degree - 2

    cases = mutations = 0
    for j in range(-6, 7):
        for k in range(-6, 7):
            degree = 2 * max(1, (abs(j) + abs(k) + 3) // 4)
            verify_degree(F(j, 2), F(k, 2), degree)
            mutations += rejected(verify_degree, F(j, 2), F(k, 2), degree - 2)
            cases += 1

    # Fit integral sqrt(x) dx and its first moment on [32^2,64^2].
    primes = [p for p in PRIMES if 1024 <= p < 4096]
    total = F(2 * (64**3 - 32**3), 3)
    moment = F(2 * (64**5 - 32**5), 5)
    n, s, t = len(primes), sum(primes), sum(p**2 for p in primes)
    slope = (moment * n - total * s) / (n * t - s**2)
    offset = (total - slope * s) / n

    def verify_fit(weights):
        assert sum(weights) == total and sum(p * w for p, w in zip(primes, weights)) == moment
        # log p >= 10 log 2 > 6.9, p^(1/4) <= 8.
        assert LOG2.lo * 10 > F("6.9") * S
        assert all((abs(w) / F("6.9") + 8)**2 <= 4 * p for p, w in zip(primes, weights))

    weights = [offset + slope * p for p in primes]
    assert n == 392
    verify_fit(weights)
    weights[0] += 1
    weights[1] -= 1
    mutations += rejected(verify_fit, weights)

    def verify_saturation(x, z, sign):
        # p = x^4 as a formal variable, z = -sign*(D*x^2-x).
        assert 4 * x**2 - abs(z) == x and z * sign < 0

    for x in range(2, 34):
        for sign in (-1, 1):
            verify_saturation(x, sign * (x - 4 * x**2), sign)
            mutations += rejected(verify_saturation, x, -sign * 4 * x**2, sign)
    print(f"PASS C: {cases} degree minima, {splits} trace splits, {n} prime weights, "
          f"64 saturation cases, {mutations} mutations caught")
    return mutations


def ordinary_moments(v):
    # U_k(t/2) has coefficient (-1)^j binom(k-j,j) at t^(k-2j).
    m = [F(1)]
    for k, value in enumerate(v, 1):
        y = value + (0 if k % 2 else (-1)**(k // 2))
        m.append(y - sum((-1)**j * comb(k-j, j) * m[k-2*j]
                         for j in range(1, k // 2 + 1)))
    return m


def hausdorff(m):
    d = len(m) - 1
    n = d // 2

    def matrix(size, entry):
        return [[entry(i+j) for j in range(size)] for i in range(size)]

    if d % 2:
        return tuple(matrix(n+1, lambda k: 2*m[k] + sign*m[k+1]) for sign in (1, -1))
    return matrix(n+1, lambda k: m[k]), matrix(n, lambda k: 4*m[k] - m[k+2])


def psd_margin(matrix):
    """Largest removable (0,0) entry, or None if the matrix is not PSD."""
    # Eliminate from the last row to leave the atom coordinate untouched.
    while len(matrix) > 1:
        pivot = matrix[-1][-1]
        col = matrix[-1][:-1]
        if pivot < 0 or (pivot == 0 and any(col)):
            return None
        matrix = [[x - (col[i]*col[j]/pivot if pivot else 0)
                   for j, x in enumerate(row[:-1])]
                  for i, row in enumerate(matrix[:-1])]
    a = matrix[0][0]
    return a if a >= 0 else None


def sparse_joint():
    def check_mass(m, mass):
        residual = [m[0] - mass, *m[1:]]
        assert all(psd_margin(a) is not None for a in hausdorff(residual))

    def characters(t):
        u = [1, t]
        for _ in range(2, 9):
            u.append(t*u[-1] - u[-2])
        return u

    cases = mutations = 0
    for mask in range(1, 32):
        nodes = [i-2 for i in range(5) if mask & (1 << i)]
        cost = sum(1 if abs(t) == 2 else 2 for t in nodes)
        for weights in ([1]*len(nodes), [t+3 for t in nodes]):
            def average(f):
                return F(sum(w*f(t) for t, w in zip(nodes, weights)), sum(weights))

            v = [average(lambda t: characters(t)[k]) - characters(0)[k]
                 for k in range(1, 9)]
            for d in range(1, 9):
                m = ordinary_moments(v[:d])
                assert m == [average(lambda t: t**k) for k in range(d+1)]
                margins = [psd_margin(a) for a in hausdorff(m)]
                assert None not in margins
                factors = (2, 2) if d % 2 else (1, 4)
                mass = min(b/g for b, g in zip(margins, factors))
                assert (mass > 0) == (0 in nodes or cost > d)
                assert mass >= average(lambda t: int(t == 0))
                check_mass(m, mass)
                mutations += rejected(check_mass, m, mass + F(1, 1000))
                cases += 1

    # Half the mass at each of 0 and 2. Singular at d=3 and d=4.
    m = ordinary_moments(list(map(F, [1, 2, 2, 2])))
    assert m == [1, 1, 2, 4, 8]
    for d in (3, 4):
        a, b = hausdorff(m[:d+1])
        assert b == [[1 if d == 3 else 2, 0], [0, 0]]
        assert psd_margin(a) == (1 if d == 3 else F(1, 2))
        check_mass(m[:d+1], F(1, 2))
    # Each parity and each matrix in isolation, including a zero diagonal
    # with nonzero off-diagonal. Only the highest moment is corrupted.
    for tail, bad in [([1, 0], 0), ([0, 5], 1), ([0, 1, -2], 0), ([0, 1, 2], 1)]:
        m = list(map(F, [1, *tail]))
        matrices = hausdorff(m)
        assert psd_margin(matrices[bad]) is None
        assert psd_margin(matrices[1-bad]) is not None
        mutations += rejected(check_mass, m, F(0))

    def mesh(p, t, a):
        assert a != 0 and a*a <= 4*p
        if t*t*p < 1:
            assert a == 1
        else:
            assert a*t > 0 and a*a <= t*t*p < (abs(a)+1)**2

    for p in PRIMES:
        for j in range(-8, 9):
            a = isqrt(p*j*j) // 4
            mesh(p, F(j, 4), (-a if j < 0 else a) or 1)
    for t, a in [(0, 0), (2, 5), (-1, 2)]:
        mutations += rejected(mesh, 5, t, a)
    assert cases == 496 and mutations == 503
    print(f"PASS H: {cases} moment and atom tests, 4 invalid sequences, "
          f"{17*len(PRIMES)} mesh points, {mutations} mutations caught")
    return mutations


if __name__ == "__main__":
    coefficients, root = local_data()
    eta_checks(coefficients)
    rounding_checks()
    pi_interval, gamma_interval = constants()
    critical_line(coefficients, pi_interval)
    bessel(root, pi_interval, gamma_interval)
    nonlinear_feedback()
    character_products()
    transfer_checks()
    residues()
    mutations = asymptotic_identities() + principal_parts() + periodic_blocks() + boundary()
    assert mutations == 462
    mutations += sparse_joint()
    assert mutations == 965
    print(f"PASS v5.0.0: all finite certificates (integer and rational arithmetic), {mutations} mutations caught")
