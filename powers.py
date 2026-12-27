"""Small exact checks for (2), (3), and the homogeneous identity behind (4)."""
from fractions import Fraction as Q
from itertools import combinations, product
from math import comb, prod


def check_restriction(m, k, j, t):
    # The first k atoms form the winning set. Two orthogonal centered contrasts.
    a = Q(k, m)
    u = [int(x < k) - a for x in range(m)]
    v = [int(x == 0)-int(x == 1) for x in range(m)]
    norm_u, norm_v = a*(1-a), Q(2, m)
    # Symmetric sum without normalization, g_i a pure power of the contrast.
    def eval_terms(xs):
        coeffs = [0]*(j+1)
        for J in combinations(xs, j):
            for mask in product((0, 1), repeat=j):
                coeffs[sum(mask)] += prod((u, v)[bit][x] for x, bit in zip(J, mask))
        return coeffs
    gram = [[0]*(j+1) for _ in range(j+1)]
    for xs in product(range(k), repeat=t):
        vals = eval_terms(xs)
        for i, g in enumerate(vals):
            for l, h in enumerate(vals):
                gram[i][l] += g*h
    for i, gs in enumerate(gram):
        for l, g in enumerate(gs):
            if l != i:
                assert g == 0
            else:
                in_norm = comb(j, i) * norm_u**(j-i) * norm_v**i
                rhs = comb(t, j)*((1-a)/a)**j * comb(j, i)/comb(t, i)/(1-a)**i
                assert Q(g, k**t*comb(t, j)) == in_norm*rhs


def check_projection(p, t, j):
    out = [{(x+i*i)%p for i in range(1, p)} for x in range(p)]
    nu = min(sum(set(T) <= O for O in out) for T in combinations(range(p), t))
    assert nu > 0
    b = Q(len(out[0]), p)
    # Use b'=1/2 for the bound, the exact b for the vectors.
    cap = Q(1, 2)
    C = max(Q(comb(j, i), comb(t, i)) / (1-cap)**i for i in range(j+1))
    D = comb(t, j)
    for kernel in ('full', 'centered'):
        h = Q(1, D) if kernel == 'centered' else cap**t
        for anchor in out:
            lhs = Q(0)
            for O in out:
                cross = Q(len(O & anchor), p)
                z = ((cross-b*b)/(b*(1-b)))**j if kernel == 'centered' else (cross/b)**t
                lhs += (1-z*z)*(cap**t*C if kernel == 'centered' else b**t)
            rem = 1+h-lhs/nu
            assert rem <= 0 or rem*rem <= 4*h


if __name__ == '__main__':
    ct = 0
    for m, k in [(3, 2), (4, 2), (6, 2), (5, 3)]:
        for t in range(2, 6):
            for j in range(2, min(t, 3)+1):
                check_restriction(m, k, j, t)
                ct += 1
    print(ct, 'conditional Gram matrices checked over the rationals')
    for p, t, j in [(7, 2, 2), (19, 3, 2), (19, 3, 3), (67, 4, 2)]:
        check_projection(p, t, j)
        print('Paley', p, 't', t, 'j', j, 'all row anchors in both tests')
