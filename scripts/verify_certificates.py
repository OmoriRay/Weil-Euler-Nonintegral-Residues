"""Recompute the certificates for Theorems A-C."""
if not __debug__:
    raise RuntimeError("Assertions required")
from math import isqrt, comb, prod, lcm, factorial
from decimal import Decimal as Z, getcontext
from fractions import Fraction as F

# Point counts and multiplicative recurrences
M = 5000
P = [p for p in range(2, M + 1) if all((p % j for j in range(2, isqrt(p) + 1)))]
c = [1] * (M + 1)
D = c[:]
tau = c[:]
A = {d: c[:] for d in (1, 2, 7, 14)}

def mul(a, b):
    return [sum((a[j] * b[k - j] for j in range(len(a)) if 0 <= k - j < len(b))) for k in range(len(a) + len(b) - 1)]
for p in P:
    roots = [0] * p
    for x in range(p):
        roots[x * x % p] += 1
    v = [1]
    for d, h in A.items():
        good = 2 * d % p != 0
        points = 1 + sum(roots[(x * x - d * d) * x % p] for x in range(p))
        t = p + 1 - points
        assert t * t <= 4 * p and (good or t == 0)
        if good:
            v = mul(v, [1, -t, p])
        for n in range(p, M + 1, p):
            h[n] = t * h[n // p] - (p * h[n // p ** 2] if good and n % p ** 2 == 0 else 0)
    a = A[1][p]
    w = [1, -a, p]
    if p == 2:
        u = [1]
    elif p == 7:
        u = [1, 0, 7]
    elif roots[2] and roots[-7 % p]:
        u = mul(w, w)
    else:
        u = [1, 0, 2 * p - a * a, 0, p * p]
    assert mul(u, u) == v
    for n in range(p, M + 1, p):
        k = 1
        while n % p ** (k + 1) == 0:
            k += 1
        D[n] *= comb(k + 3, 3)
        tau[n] *= k + 1
        c[n] = -sum((u[j] * c[n // p ** j] for j in range(1, min(k + 1, len(u)))))
assert all((c[p] ** 2 <= 16 * p for p in P))
assert all((abs(c[m * m]) <= m * tau[m] for m in range(1, 71)))
assert all((c[n] ** 2 <= n * D[n] ** 2 and (3 * D[n] <= 4 * n if n % 2 else not c[n]) for n in range(1, M + 1)))
I = [n for n in range(1, M + 1) if c[n]]
assert all((n in P or isqrt(n) ** 2 == n for n in I if n < 1000))

# Machin and Euler-Maclaurin constants
getcontext().prec = 100
assert len(P) == 669 and len(I) == 121
assert [(a[5], a[17]) for a in A.values()] == [(-2, 2), (2, 2), (2, -2), (-2, -2)]
assert [c[n] for n in (1, 9, 25, 49, 81, 121, 113, 137)] == [1, -6, -6, -7, 27, -22, -28, -44]
assert A[1][1:9] == [1, 0, 0, 0, -2, 0, 0, 0]
assert A[2][1:17] == [1, 0, 0, 0, 2, 0, 0, 0, -3, 0, 0, 0, -6, 0, 0, 0]
assert 32 * 64 * 1568 * 3136 == 100352 ** 2
print('PASS 669 primes, local polynomials and coefficients through 5000')

def atan_inv(n):
    return sum((Z((-1) ** i) / ((2 * i + 1) * n ** (2 * i + 1)) for i in range(80)))
p0 = 16 * atan_inv(5) - 4 * atan_inv(239)
C = 4 * p0 / Z(100352).sqrt().sqrt()
bernoulli = [F(1)]
for j in range(1, 43):
    bernoulli.append(-sum((comb(j + 1, k) * v for k, v in enumerate(bernoulli))) / (j + 1))
G = sum((1 / Z(j) for j in range(1, 1001))) - Z(1000).ln() - Z(1) / 2000
for j in range(2, 41, 2):
    G += Z(bernoulli[j].numerator) / (bernoulli[j].denominator * j * 1000 ** j)
assert Z('.7059') < C < Z('.7062')

assert 16 * 10**110 < 161 * 5**161
assert abs(bernoulli[42]) * 10**105 < 42 * 1000**42
assert C * Z(M).sqrt() < 50
assert 10 * 202**2 * 25**402 * 10**180 < factorial(201)**2
assert 50 * 625 * 203**2 < 202**4


def pair(n):
    x = C * Z(n).sqrt()
    b = Z(1)
    h = (2 / x).ln() - G
    f = h
    g = h - Z('.5')
    for j in range(1, 201):
        b *= x * x / (4 * j * j)
        h += Z(1) / j
        f += b * h
        g += b * ((j + 1) * h - Z('.5'))
    return (c[n] * f, c[n] * g)


V = {n: pair(n) for n in I}

# Outward bounds, including the omitted infinite tails
groups = [[1], [9, 25, 49], [81], [121], [113, 137], [p for p in P if 193 <= p < 1000], [m * m for m in range(13, 32, 2)], range(1000, 5001)]
assert sorted((n for row in groups for n in row if c[n])) == I
upper = list(map(Z, '.656 -.722 .024 0 .0165 .009 .006 .0003'.split()))
lower = list(map(Z, '.250 .150 -.0816 0 -.0726 -.1026 -.0684 -.004'.split()))

def tail(u, q, h, a):
    r = Z(u).sqrt()
    b = Z('.7059')
    delta = b - (2 * a + 1) / r
    assert delta > 0
    return Z(h) * r.sqrt() ** int(4 * a) * (-b * r).exp() * (1 + 2 * r / (q * delta))

def tails(u):
    return (tail(u, 1, 2, Z('1.25')), tail(u, 1, '.72', Z('1.75')))
assert tail(193, 8, 6, Z('.25')) < Z('.00839')
ratio = Z('-1.4118').exp()
assert 3 * Z('-9.1767').exp() * (13 + 2 * ratio / (1 - ratio)) / (1 - ratio) < Z('.00560')
assert 2 * (Z('.7062') / 2 + 3 / (16 * Z(1000).sqrt())) < Z('.719')
assert C * Z(1000).sqrt() / 2 + Z(3) / 16 < Z('11.4')
assert tails(1000)[0] < Z('.000244') and tails(1000)[1] < Z('.00293')
assert tails(5001)[0] < Z('4e-15') and tails(5001)[1] < Z('1e-13')
assert Z('.650') < V[1][0] < Z('.656')
assert (p0 / Z('1.4118')).sqrt() < Z('1.5')
for row, low in zip(groups[1:5], ['.331', '-.056', '.012', '.037']):
    assert Z(low) < sum(V[n][1] for n in row) < Z(low) + Z('.001')
assert V[81][0] < Z('.023') and V[113][0] + V[137][0] < Z('-.011')
for row, U, L in zip(groups, upper, lower):
    f, g = map(sum, zip(*(V[n] for n in row if n in V)))
    print('Bessel', f'{f:.14f}', f'{g:.14f}')
    assert f + Z('2e-13') < U and g - Z('2e-13') > L
assert sum(upper) == Z('-.0102') and sum(lower) == Z('.0708')
for n, u in zip([9, 25, 49], ['-.583', '-.112', '-.027']):
    assert V[n][0] + Z('1e-20') < Z(u)
print('PASS Bessel sums through 5000', *(f'{sum(z):.15f}' for z in zip(*V.values())))

# Midpoint error budget
base = Z('.11')

def omitted(start, step):
    return 4 / base * (-base * start).exp() / (1 - (-base * step).exp())
mid = 5 * 192 / (24 * base ** 2 * 1024 ** 2)
assert omitted(161, 1) < Z('7.11e-6') and omitted(148, 148) < Z('3.1e-6')
err = Z('.0032')
rounding = Z('0.00000051')
assert mid < Z('.003153') and Z(5).exp() > 148
assert mid + omitted(161, 1) + omitted(148, 148) + rounding < err
extra = 5 + 1 / (148 * base)
assert 6 * mid + 5 * omitted(161, 1) + extra * omitted(148, 148) + rounding < Z('.019')
assert 7**82 * 10**52 < 6 * factorial(82)
assert 8 * Z('.01') / base**2 < Z('6.62')
display = {
    1: '0.590170 0.377803 0.375244',
    2: '1.180341 0.587504 0.580975',
    7: '18.667883 4.762483 4.656309',
    14: '26.658474 0.034618 -0.137521',
}
getcontext().prec = 45

def trig(x, k):
    v = x if k else Z(1)
    s = v
    for j in range(2 + k, 82 + k, 2):
        v = -v * x * x / (j * (j - 1))
        s += v
    return s


for d, N in zip(A, [32, 64, 1568, 3136]):
    k = int(d >= 7)
    q = 2 * p0 / Z(N).sqrt()
    T = [Z(0)] * 3
    for j in range(5120):
        u = Z(2 * j + 1) / 2048
        x = u.exp()
        r = (-q * x).exp()
        y = Z(0)
        for n in range(160, 0, -1):
            y = (y + A[d][n]) * r
        for i, z in enumerate([u if k else 1, trig(u * 136 / 100, k), trig(u * 137 / 100, k)]):
            T[i] += 2 * x * y * z
    print(d, *(f'{z / 1024:.10f}' for z in T))
    center, left, right = [z / 1024 for z in T]
    assert ' '.join(f'{z / 1024:.6f}' for z in T) == display[d]
    assert q > base and center > Z('.019')
    if d != 14:
        assert min(left, right) - err > 4 * Z('.01') / q ** 2
    else:
        assert left > err and right < -err
        assert (right - left + 2 * err) * 100 < Z('-16.57') < -8 * Z('.01') / q ** 2
print('PASS central orders and isolated simple zero')

# Corner search with a common denominator and relaxed free coordinates
for d, expected in [(10, F(1687949, 627)), (20, F(5549873002541, 1529811)), (50, F(21561881867144902129074112592336759, 3898178320120162441))]:
    J = range(1, d + 1)
    X = [4 * j + (j <= d // 2) for j in J]
    W = sum((prod((F(y, abs(x - y)) for y in X if y != x)) for x in X))

    def factors(x, k):
        a, b = [F(y, abs(x - y)) if x // 4 != k else F(1) for y in [4 * k, 4 * k + 1]]
        L = lcm(a.denominator, b.denominator)
        return (L, int(a * L), int(b * L))
    B = [[factors(x, k) for k in J] for j in J for x in (4 * j, 4 * j + 1)]
    L = lcm(*(prod((a for a, b, c0 in row)) for row in B))
    V = [L // prod((a for a, b, c0 in row)) * prod((max(b, c0) for a, b, c0 in row)) for row in B]
    order = sorted(range(d), key=lambda j: abs(2 * j + 1 - d))

    def visit(i, v):
        if sum(map(max, v[::2], v[1::2])) <= int(W * L):
            return
        assert i < d
        j = order[i]
        for bit in (0, 1):
            w = [t // max(row[j][1:]) * row[j][1 + bit] for t, row in zip(v, B)]
            w[2 * j + 1 - bit] = 0
            visit(i + 1, w)
    assert W == expected and W < F(10, 3) ** d
    visit(0, V)
    print('PASS grid', d, W)
