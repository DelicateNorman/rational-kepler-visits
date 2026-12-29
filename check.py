"""Exact arithmetic checks for rational orbital time differences."""

from fractions import Fraction as Q
from functools import cache
from math import gcd

ORDERS = (*range(2, 11), 12)
DRIFT = (4, 5, 7, 8)
LIFTS = {1, 2, 4, 5, 7, 8, 11, 14, 17}


def check(ok):
    if not ok:
        raise ArithmeticError("failed arithmetic check")


def trim(a):
    while a and not a[-1]:
        a.pop()
    return a


def divide(a, b):
    check(b[-1] == 1)
    a = trim(list(a))
    q = [0] * (len(a) - len(b) + 1)
    while len(a) >= len(b):
        r = len(a) - len(b)
        z = a[-1]
        q[r] = z
        for i, y in enumerate(b):
            a[r + i] -= z * y
        trim(a)
    return q, a


@cache
def cyclo(n):
    p = [-1] + [0] * (n - 1) + [1]
    for d in range(1, n):
        if n % d == 0:
            p, r = divide(p, cyclo(d))
            check(not r)
    return p


def norm_table():
    records = {
        2: ([1, 2, 2], [2, Q(3, 2), Q(3, 2), Q(5, 4)]),
        3: ([1, 1], [Q(1, 2), Q(1, 2), Q(4, 9), Q(4, 9)]),
        5: ([2], [Q(1, 2), Q(2, 5), Q(2, 5), Q(2, 5)]),
    }
    for q, (powers, targets) in records.items():
        for a in range(1, 11):
            terms = {}
            for i, c in enumerate(powers, 1):
                j = max(a - i, 0)
                terms[j] = max(c, terms.get(j, 0))
            phi = lambda j, q=q: (q - 1) * q ** (j - 1) if j else 1
            check(
                sum(c * Q(phi(j), phi(a)) for j, c in terms.items())
                == targets[min(a, 4) - 1]
            )
    check(2**225 * 3**80 * 5**72 > Q(737, 100) ** 180)
    check((Q(184, 100) ** 2 - 2) ** 2 < 2)
    check(184 * 737 > 13 * 10000)
    print("Prime exponents and norm thresholds passed")


def single():
    for n in range(15, 30):
        k = {15: 5, 21: 7, 24: 8}.get(n, 4)
        d = n // gcd(n, k)
        check(k in DRIFT and d > 1 and sum(cyclo(d)) > 1)
    print("All fifteen single-polygon obstructions passed")


def moments(times):
    for k in ORDERS:
        for weight in [0, 1] if k in DRIFT else [0]:
            p = [0] * 30
            for n in times:
                p[n * k % 30] += n if weight else 1
            if divide(p, cyclo(30))[1]:
                return False
    return True


def rank(times):
    p = 31
    z = 3
    check(len({pow(z, i, p) for i in range(30)}) == 30 and pow(z, 30, p) == 1)
    mat = [
        [pow(z, k * n, p) for k in range(-4, 5)]
        + [n * pow(z, k * n, p) % p for k in (-2, -1, 1, 2)]
        for n in times
    ]
    r = 0
    for j in range(13):
        i = next((a for a in range(r, len(mat)) if mat[a][j]), None)
        if i is None:
            continue
        mat[i], mat[r] = mat[r], mat[i]
        inverse = pow(mat[r][j], -1, p)
        mat[r] = [v * inverse % p for v in mat[r]]
        for i in range(r + 1, len(mat)):
            factor = mat[i][j]
            mat[i] = [(a - factor * b) % p for a, b in zip(mat[i], mat[r])]
        r += 1
    return r


def final():
    h = [i + 30 * (i in LIFTS) for i in range(30)]
    check(min(h) == 0 and max(h) == 47 and 47 * 5 < 8 * 30)
    check(moments(h))
    check(rank(h) == 13 and rank([16, *range(18, 30)]) == 13)
    p = [0] * 19
    p[0] = 1
    for i in LIFTS:
        p[i] -= 1
        p[i + 1] += 1
    for d in (6, 15, 30):
        p, r = divide(p, cyclo(d))
        check(not r)
    check(p == [1])
    print("Thirty visits span 47/30 turns, all moments vanish, rank 13 modulo 31")
    checks = 0
    for j in range(1, 19):
        candidate = h.copy()
        candidate[j] = j if j in LIFTS else j + 30
        check(not moments(candidate))
        checks += 1
    for j in range(30):
        check(not moments(h[:j] + h[j + 1 :]))
        checks += 1
    print("Rejected lift changes and deletions", checks)


if __name__ == "__main__":
    norm_table()
    single()
    final()


def enumerate_lifts():
    # Enumerate all patterns via a binary reflected Gray code.
    # At each step update the four weighted equations modulo 31.
    powers = [[pow(3, k * j, 31) for k in DRIFT] for j in range(30)]
    v = [sum(j * row[i] for j, row in enumerate(powers)) % 31 for i in range(4)]
    candidates = []
    previous = 0
    for step in range(1 << 18):
        mask = step ^ (step >> 1)
        if step:
            bit = (mask ^ previous).bit_length()
            delta = 30 if mask > previous else -30
            v = [(a + delta * b) % 31 for a, b in zip(v, powers[bit])]
        previous = mask
        if not any(v):
            candidates.append({j + 1 for j in range(18) if mask >> j & 1})
    check(candidates == [LIFTS])
    print("Unique modular survivor among 262144 lift patterns")


if __name__ == "__main__":
    enumerate_lifts()
