"""Exact checks for the two maps of the paper (Python standard library only).

For a map f = N/D of degree d on P^1(Q), written with N, D in Q[z], the script checks
  1. gcd(N, D) = 1 and max(deg N, deg D) = d, so f has degree d;
  2. the listed points of P^1(Q) form a single cycle of exactly the stated length;
  3. f has no totally ramified fixed point in P^1 over the algebraic closure of Q.
For 3: a finite point a with D(a) != 0 is a fixed point of local degree d exactly when
N(t) - a D(t) vanishes to order d at t = a, that is when H_k(a) = 0 for k = 0..d-1 with
H_k(z) = N^(k)(z) - z D^(k)(z). Coprimality of N and D excludes a common root a with
D(a) = 0, so f has no finite totally ramified fixed point iff gcd(H_0, ..., H_{d-1}) is
constant. Infinity is handled by applying the same test to 1/f(1/z).
All arithmetic is in exact rationals.
"""
from fractions import Fraction as Fr


def trim(p):
    p = list(p)
    while p and p[-1] == 0:
        p.pop()
    return p


def deg(p):
    return len(trim(p)) - 1


def ev(p, x):
    s = Fr(0)
    for c in reversed(p):
        s = s * x + c
    return s


def deriv(p):
    return [i * p[i] for i in range(1, len(p))]


def sub(p, q):
    n = max(len(p), len(q))
    return trim([(p[i] if i < len(p) else 0) - (q[i] if i < len(q) else 0) for i in range(n)])


def mulz(p):
    return [Fr(0)] + list(p)


def pmod(a, b):
    a = trim(a)
    b = trim(b)
    while len(a) >= len(b):
        c = a[-1] / b[-1]
        k = len(a) - len(b)
        a = trim([a[i] - (c * b[i - k] if i >= k else 0) for i in range(len(a))])
    return a


def pgcd(a, b):
    a, b = trim(a), trim(b)
    while b:
        a, b = b, pmod(a, b)
    return a


def image(N, D, d, pt):
    """pt is (x, y) homogeneous; returns homogeneous image."""
    x, y = pt
    u = sum(N[i] * x**i * y**(d - i) for i in range(len(N)))
    v = sum(D[i] * x**i * y**(d - i) for i in range(len(D)))
    assert (u, v) != (0, 0)
    return (u, v)


def same(p, q):
    return p[0] * q[1] == p[1] * q[0]


def no_tr_fixed(N, D, d):
    Hs = []
    Nk, Dk = list(N), list(D)
    for k in range(d):
        Hs.append(sub(Nk, mulz(Dk)))
        Nk, Dk = deriv(Nk), deriv(Dk)
    g = trim(Hs[0])
    for q in Hs[1:]:
        g = pgcd(g, q)
    return deg(g) <= 0


def reverse(p, d):
    p = list(p) + [Fr(0)] * (d + 1 - len(p))
    return trim(list(reversed(p)))


def check(name, N, D, cycle):
    N = [Fr(c) for c in N]
    D = [Fr(c) for c in D]
    d = max(deg(N), deg(D))
    g = pgcd(N, D)
    assert deg(g) == 0, 'N and D share a factor'
    print(f'{name}: degree {d}, gcd(N, D) = 1')
    pts = [(Fr(x), Fr(y)) for x, y in cycle]
    for i in range(len(pts)):
        for j in range(i):
            assert not same(pts[i], pts[j]), 'points not distinct'
    for i, p in enumerate(pts):
        img = image(N, D, d, p)
        assert same(img, pts[(i + 1) % len(pts)]), (name, i)
        print(f'  [{p[0]}:{p[1]}] -> (F, G) = ({img[0]}, {img[1]})')
    show = ['oo' if y == 0 else str(x / y) for x, y in pts]
    print(f'{name}: cycle of exact length {len(pts)}: ' + ' -> '.join(show) + ' -> ' + show[0])
    # finite totally ramified fixed points, then infinity via 1/f(1/z) = rev(D)/rev(N)
    fin = no_tr_fixed(N, D, d)
    inf = no_tr_fixed(reverse(D, d), reverse(N, d), d)
    print(f'{name}: no totally ramified fixed point: finite {fin}, after z -> 1/z {inf}')
    assert fin and inf
    print(f'{name}: PASS')


# coefficients listed from the constant term up
check('cubic',
      [12, -29, -98, 0],
      [12, 34, -100, -176],
      [(1, 0), (0, 1), (1, 1), (1, 2), (3, 2), (1, 3), (-3, 2), (-1, 2), (-1, 4)])

check('quartic',
      [12, -29, -89, 273, -135],
      [0, 129, -525, 579, -135],
      [(0, 1), (1, 0), (1, 1), (2, 3), (-3, 1), (3, 5), (-1, 1), (1, 3), (1, 5), (1, 2), (-1, 3)])


# controls: maps conjugate to polynomials must be caught by the ramification test
assert no_tr_fixed([Fr(-1), Fr(0), Fr(1)], [Fr(1)], 2)  # z^2-1: no finite one ...
assert not no_tr_fixed(reverse([Fr(1)], 2), reverse([Fr(-1), Fr(0), Fr(1)], 2), 2)  # ... but infinity is caught
assert not no_tr_fixed([Fr(0), Fr(0), Fr(1)], [Fr(-1), Fr(2)], 2)  # z^2/(2z-1), conjugate of z^2, fixed point 1
print('controls: z^2-1 and z^2/(2z-1) are detected as conjugate to polynomials')


# ---- the modular certificates quoted in the paper ----
def red(p, m):
    return trim([c % m for c in p])


def mmod(a, b, m):
    a, b = red(a, m), red(b, m)
    inv = pow(int(b[-1]), -1, m)
    while len(a) >= len(b):
        c = (a[-1] * inv) % m
        k = len(a) - len(b)
        a = red([a[i] - (c * b[i - k] if i >= k else 0) for i in range(len(a))], m)
    return a


def monic(p, m):
    p = red(p, m)
    inv = pow(int(p[-1]), -1, m)
    return [int(c * inv) % m for c in p]


def remainders(a, b, m):
    """Monic forms of the successive nonzero remainders of the Euclidean algorithm mod m."""
    out = []
    a, b = red(a, m), red(b, m)
    while b:
        a, b = b, mmod(a, b, m)
        if b:
            out.append(monic(b, m))
    return out


def polymul(a, b):
    out = [Fr(0)] * (len(a) + len(b) - 1)
    for i, x in enumerate(a):
        for j, y in enumerate(b):
            out[i + j] += x * y
    return trim(out)


def evm(p, x, m):
    return int(ev([Fr(c) for c in p], Fr(x))) % m


def show(p):
    return ' + '.join(f'{int(c)}z^{i}' for i, c in reversed(list(enumerate(p))) if c)


N3 = [Fr(c) for c in [12, -29, -98]]
D3 = [Fr(c) for c in [12, 34, -100, -176]]
print('cubic mod 13: N =', show(red(N3, 13)), '| D =', show(red(D3, 13)))
r = mmod(D3, N3, 13)
print('cubic mod 13: remainder of D on division by N =', show(r), '; N(9) =', evm(N3, 9, 13))
assert r == [11, 6] and evm(N3, 9, 13) == 3 and (6 * 9 + 11) % 13 == 0
H = sub(N3, mulz(D3))
L1 = sub(deriv(N3), mulz(deriv(D3)))
L2 = sub(deriv(deriv(N3)), mulz(deriv(deriv(D3))))
print('cubic: H =', show(H), '| L1 =', show(L1), '| L2 =', show(L2))
assert H == [12, -41, -132, 100, 176] and L1 == [-29, -230, 200, 528] and L2 == [-196, 200, 1056]
assert red(L2, 5) == [4, 0, 1] and evm(L1, 1, 5) == 4 and evm(H, -1, 5) == 2
print('cubic mod 5: L2 = z^2 - 1, L1(1) = 4, H(-1) = 2')

N4 = [Fr(c) for c in [12, -29, -89, 273, -135]]
D4 = [Fr(c) for c in [0, 129, -525, 579, -135]]
print('quartic mod 17: N =', show(red(N4, 17)), '| D =', show(red(D4, 17)))
rs = remainders(N4, D4, 17)
print('quartic mod 17: monic remainders for (N, D):', ' ; '.join(show(x) for x in rs))
assert rs[-1] == [1]
F4 = sub(N4, mulz(D4))
W4 = sub(polymul(deriv(N4), D4), polymul(N4, deriv(D4)))
print('quartic: F = N - zD =', show(F4))
print('quartic: W = N\'D - ND\' =', show(W4))
print('quartic mod 17: monic F =', show(monic(F4, 17)), '| monic W =', show(monic(W4, 17)))
rs = remainders(W4, F4, 17)
print('quartic mod 17: monic remainders for (W, F):', ' ; '.join(show(x) for x in rs))
assert rs[-1] == [1] and len(F4) == 6 and F4[-1] % 17 != 0
print('certificates: PASS')
