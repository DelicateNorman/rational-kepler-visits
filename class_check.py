"""Exact examples for Section 4 only. Uses the standard library and check.py."""

from check import check, cyclo, divide


def residue(order, terms):
    """Return the canonical remainder of a sum of powers at a primitive root."""
    poly = [0] * order
    for exponent, weight in terms:
        poly[exponent % order] += weight
    return divide(poly, cyclo(order))[1]


def seventh(L, d, visits, weighted):
    # D = 7*L*d, omega = exp(2*pi*i/(7*L)), xi = exp(2*pi*i/d).
    # (omega*xi)^7 has exponent d+7*L at a primitive (L*d)-th root.
    return residue(L * d, (((d + 7 * L) * n, n if weighted else 1) for n in visits))


def beta(d, visits, weighted, k):
    return residue(d, ((k * n, n if weighted else 1) for n in visits))


def counterexamples():
    # D=49. The seven consecutive exponents obey only the ordinary test.
    visits = list(range(7))
    check(not seventh(7, 1, visits, False))
    check(bool(seventh(7, 1, visits, True)))
    check(beta(1, visits, False, 1) == [7])
    # Squaring the geometric sum kills its derivative as well. This
    # 49-visit example violates the size bound, with seven occupied classes.
    square = [i + j for i in visits for j in visits]
    for weighted in (False, True):
        check(not seventh(7, 1, square, weighted))
        check(beta(1, square, weighted, 1) == [294 if weighted else 49])
    print("D=49: the old inference fails for P7 alone and outside the size bound for both tests")


def examples():
    for L in (1, 7, 49):
        if L > 1:
            h = L // 7
            check(cyclo(L) == [int(i % h == 0) for i in range(6 * h + 1)])
            # Four occupied classes of size seven, including the last residue.
            visits = [r for r in (0, 1, L - 2, L - 1) for _ in range(7)]
            check(bool(seventh(L, 1, visits, False)))
        for d in (3, 5):
            # A translated square of a regular d-gon per occupied class.
            offsets = (0, 1, L - 1) if L > 1 and d == 3 else (0,)
            groups = [
                [r + L * (i + j) for i in range(d) for j in range(d)]
                for r in offsets
            ]
            visits = [n for group in groups for n in group]
            check(len(visits) <= 30)
            for weighted in (False, True):
                check(not seventh(L, d, visits, weighted))
                for group in groups:
                    check(not beta(d, group, weighted, 7))
                    check(not beta(d, group, weighted, 1))
            check(bool(seventh(L, d, visits[1:], False)))
            # Preserve all seventh powers but spoil the weighted identity.
            moved = visits.copy()
            moved[0] += L * d
            check(not seventh(L, d, moved, False))
            check(bool(seventh(L, d, moved, True)))
        print("L =", L, "class identities passed, deletions and weight changes detected")


if __name__ == "__main__":
    counterexamples()
    examples()
