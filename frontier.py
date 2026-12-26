"""Finite tests for the three notes. Standard Python 3.10+, no network.

No asymptotic conclusion is inferred from these experiments.
"""
from collections import Counter
from fractions import Fraction as F
from itertools import combinations as choose, permutations, product
from math import comb, log, log1p, prod


def product_test():
    """Check sampling with one saturated index and asymmetric other weights."""
    w, n = [0, 1, 2, 4, 7, 11], 3
    mass = {(0,) + y: prod(w[i] for i in y) for y in choose(range(1, len(w)), n - 1)}
    total = sum(mass.values())
    x = [F(sum(v for y, v in mass.items() if i in y), n * total) for i in range(len(w))]
    assert n*x[0] == 1 and sum(x) == 1
    for i, j in permutations(range(1, len(w)), 2):
        assert F(w[i], w[j]) <= x[i] / (x[j] * (1 - n*x[i]))
    count = 0
    for t in product(range(4), repeat=len(w)):
        lhs = F(sum(v * prod(t[i] for i in y) for y, v in mass.items()), total)
        assert lhs <= sum(a*b for a, b in zip(t, x)) ** n
        count += 1
    print(f"Product sampling, including saturation: {count} vectors checked")


def uniform_cost():
    """Show why unweighted targets can be poor even for independent edges."""
    n, m = 6, 40
    eps = F(1, 1000)
    # A vertex i in a transitive base beats exactly i other vertices.
    cost = sum(comb(i, j) * comb(m-1-i, n-j) * (1-eps)**j * eps**(n-j)
               for i in range(m) for j in range(n+1)) / comb(m, n)
    assert cost > m * F(1, 2)**n
    print(f"Transitive base, n={n}, M={m}, eps={eps}: uniform cost {float(cost):.6f}, "
          f"fixed-point upper bound {float(m * F(1, 2)**n):.6f}")


def injection_test():
    """Double count shared requirements vs exact integration over noise bits."""
    eps = F(1, 5)
    n, ell, m = 2, 2, 3
    # m strong opponents beat every target. Compare two target sets.
    for j in range(n+1):
        a = tuple(range(n))
        b = tuple(range(n-j, 2*n-j))

        def assignments(y):
            return Counter(frozenset((i, y[t//ell]) for i, t in enumerate(p))
                           for p in permutations(range(n*ell), m))

        left, right = assignments(a), assignments(b)
        terms = sum(left.values())
        exact = sum(u*v*eps**(-len(s & t)) for s, u in left.items()
                    for t, v in right.items()) / terms**2
        bits = list(product(range(m), sorted(set(a+b))))
        integrated = F(0)
        for mask in range(1 << len(bits)):
            losses = {e for i, e in enumerate(bits) if mask >> i & 1}
            hits = [sum(u for s, u in table.items() if s <= losses) for table in (left, right)]
            prob = eps**len(losses)*(1-eps)**(len(bits)-len(losses))
            integrated += prob * prod(hits) / terms**2 / eps**(2*m)
        bound = (1 + (1/eps - 1) * F(ell, ell*n-m+1))**(ell*j)
        assert integrated == exact <= bound
        print(f"Injection test, overlap {j}: joint mean {exact}, bound {bound}")


def intersections():
    # The exponents in Section 5 of blocks.tex, compared without logarithms.
    assert 16**12 < 13**13
    assert 2**13 * 6**6 * 7**7 > 13**13
    assert 13**13 * 5**10 > 6**12 * 7**14
    print("Fixed weight 6n on 13n rows: three integer inequalities verified")
    # Also bound the failure probabilities for a finite instance without rounding.
    n = 512
    den = comb(13*n, 6*n)
    mu = F(2**n * comb(12*n, 6*n), den)
    bad = F(4**n * (n+1)*comb(6*n, n)*comb(7*n, 5*n), den)
    assert mu > 13*n + 100 and bad < F(1, 2**100)
    # exp(-mu) <= 2^(-mu), so the total failure rate is < 2^(-99).
    print(f"n={n}: union bound below 2^-99")
    for k in (2, 3, 4, 8, 16, 32):
        p = 2.0**(-k)
        lo, hi = 2**k, 8*k*2**k
        for _ in range(80):
            x = (lo + hi) / 2
            val = -log(x*p) + (x-1)*(log1p(-1/x)-log1p(-p))
            if val < k*log(2):
                lo = x
            else:
                hi = x
        print(f"Numerical root, k={k}: X_k/2^k = {lo*p:.5f}")


def quotient_test():
    """Check the diameter lemma's conclusion on all nonempty subsets of F_2^4."""
    space = range(16)
    counts = Counter()

    def extend(s, x):
        return s | {y ^ x for y in s}

    for mask in range(1, 1 << len(space)):
        u = [x for x in space if mask >> x & 1]
        span = {0}
        for x in u:
            span = extend(span, x)
        short = set(u) | {0} | {x ^ y for x, y in choose(u, 2)}
        # Greedily quotient by the summands in a shortest representation.
        h = []
        while short != span:
            for d in range(3, 5):
                new = next((p for p in choose(u, d) if xor_sum(p) not in short), None)
                if new:
                    break
            assert new
            h.extend(new)
            for x in new:
                short = extend(short, x)
        assert len(set(h)) == len(h)
        assert (1 << len(h)) * len(u)**3 <= 16**3
        counts[len(h)] += 1
    print(f"Quotient test, all nonempty subsets of F_2^4 by number of selected vectors: {dict(sorted(counts.items()))}")


def xor_sum(t):
    x = 0
    for y in t:
        x ^= y
    return x


if __name__ == "__main__":
    product_test()
    uniform_cost()
    injection_test()
    intersections()
    quotient_test()
