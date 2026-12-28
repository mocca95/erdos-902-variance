"""Finite exact checks for product.md. Run with python3 product.py (Python 3.10+).

All weights are integers until normalized. The assertions cover the printed
instances only. No numerical eigensolver or tolerance is used.
"""
from collections import Counter
from fractions import Fraction as F
from itertools import product
from math import comb, lcm, prod

if not __debug__:
    raise RuntimeError("Run without -O so that all checks are enabled.")

counts = Counter()


def dot(x, y):
    return sum(a * b for a, b in zip(x, y))


def extension_cap(a, th, power):
    """Explicit sufficient derivative bound for p=1/power.

    By concavity of z^(1-p), (x-1)/(1-x^(p-1)) <= (x+p)/(1-p):
    for x>=1 take z=1/x, for x<=1 take z=x and use x^(1-p)<=x+p.
    Bound R'/G_p' by th*(D-rs)*(D+1)/(D^2*(1-p)) and maximize in 1/D.
    """
    p = F(1, power)
    eta = th/(th+(1-th)*a)
    rs = 1-eta*(1+p)
    assert 0 < rs < 1
    bound = th*(1+rs)**2/(4*(1-p)*rs)
    assert bound < 1
    return bound


def reverse(pairs, levels, power=2):
    """Build the full joint law of independent (U,V) pairs, up to scale."""
    inputs = list(product(*(O for w, O, theta in pairs)))
    outputs = list(product(*(range(len(w)) for w, O, theta in pairs)))
    joint = [[prod(w[i] * (th.numerator * sum(w) * (i == j)
                          + (th.denominator - th.numerator) * w[j])
                   for i, j, (w, O, th) in zip(u, v, pairs))
              for v in outputs] for u in inputs]
    rows = list(map(sum, joint))
    cols = list(map(sum, zip(*joint)))
    total = sum(rows)
    gs = [(tuple(x*x for x in k), dot(cols, k)**2)
          for k in product(range(levels), repeat=len(outputs))]
    for h in product(range(levels), repeat=len(inputs)):
        # f^(1/power)=h and sqrt(g)=k. B(v) is the numerator of E[f|V=v].
        f = tuple(x**power for x in h)
        B = [dot(f, column) for column in zip(*joint)]
        hpow = dot(rows, h)**power
        for g, k2 in gs:
            assert total**(power+1) * dot(B, g) >= hpow * k2       # (5)
        counts["(5)", power] += len(gs)
        if not any(h):
            continue
        assert min(B) > 0
        inv = sum(F(c*c, b*total) for c, b in zip(cols, B))
        assert inv * F(hpow, total**power) <= 1                   # (6)
        counts["(6)", power] += 1
        if len(pairs) == 1:
            w, O, th = pairs[0]
            a = F(sum(w[i] for i in O), sum(w))
            b = th + (1-th)*a
            eta = th/b
            mean = F(dot(rows, f), total)
            D = [F(x, c)/mean for x, c in zip(B, cols)]
            for j, d in enumerate(D):
                assert d == (1-eta + eta*f[O.index(j)]/mean if j in O else 1)
            if power == 2:
                hnorm2 = F(hpow, total**2) / mean
                ratio = sum(F(r*x, total)/mean/D[i] for (i,), r, x in zip(inputs, rows, f))
                assert hnorm2 <= ratio <= 1
                assert inv * mean == 1 + b*eta/(1-eta)*(1-ratio) <= 2-hnorm2
                counts["scalar identities"] += 1
            else:
                term = sum(F(r, total)*th*eta*(x/mean-1)**2/D[i]
                           for (i,), r, x in zip(inputs, rows, f))
                assert inv*mean == 1+term
    counts[f"joint laws t={len(pairs)}", power] += 1


def reverse_grid():
    for w in ((1, 1, 2), (1, 3, 5), (1, 2, 3)):
        for mask in range(1, 8):
            O = tuple(i for i in range(3) if mask >> i & 1)
            a = F(sum(w[i] for i in O), sum(w))
            for th in (F(1, 4), F(1, 3), F(2, 5), F(1, 2)):
                if th**2 <= a*(1-th)**2:
                    counts["scalar boundary"] += int(th**2 == a*(1-th)**2)
                    reverse([(w, O, th)], 3)
    binary = ((1, 2), (0, 1), F(1, 2))
    reverse([((1, 3, 5), (0, 1), F(2, 5)), binary], 3)
    reverse([binary]*3, 2)
    print("Reverse inequality, square roots on {0,1,2} (binary cube on {0,1})")
    for key in ("joint laws t=1", "joint laws t=2", "joint laws t=3", "(5)", "(6)"):
        print(f"  {key}: {counts[key, 2]}")
    print(f"  scalar boundary: {counts['scalar boundary']}")
    print(f"  scalar identities: {counts['scalar identities']}")
    pair = ((1, 2, 3), (0, 1), F(3, 5))
    reverse([pair], 3, 64)
    reverse([pair]*2, 2, 64)
    bound = extension_cap(F(1, 2), F(3, 5), 64)
    print("Extension at a=1/2, theta=3/5, p=1/64")
    print(f"  derivative bound: {bound}")
    print(f"  (5) with f^p: {counts['(5)', 64]}, (6) with f^p: {counts['(6)', 64]}")


def psd(matrix):
    """Exact Schur complements, including singular matrices."""
    assert all(list(col) == row for col, row in zip(zip(*matrix), matrix))
    while matrix:
        pivot, *tail = matrix[0]
        assert pivot >= 0
        if not pivot:
            assert not any(tail)
            matrix = [row[1:] for row in matrix[1:]]
        else:
            matrix = [[z - row[0]*b/pivot for z, b in zip(row[1:], tail)]
                      for row in matrix[1:]]
    counts["PSD"] += 1


def refresh(p, w, t, th):
    """Apply the independent channel in t sweeps to an unnormalized array."""
    size = len(w)
    r, s = th.numerator, th.denominator
    p = p.copy()
    for j in range(t):
        stride = size**j
        for base in range(0, len(p), stride*size):
            for i in range(base, base+stride):
                block = slice(i, i+stride*size, stride)
                old = p[block]
                mass = sum(old)
                p[block] = [r*sum(w)*x + (s-r)*mass*y for x, y in zip(old, w)]
    return p


def walsh(w, sets, q, t, inner):
    """Enumerate all words for every ordered list, including repetitions."""
    for h in range(1, t+1):
        m = 2**h
        signs = [[(-1)**((j & mask).bit_count()) for mask in range(m)] for j in range(m)]
        second = [0]*m
        for x in product(range(len(w)), repeat=h):
            weight = prod(w[i] for i in x)
            masses = [0]*m
            coeff = [0]*m
            for y, O in enumerate(sets):
                # Bit 1 denotes a nonwin. Compute c_J directly from sign products.
                masses[sum((i not in O) << k for k, i in enumerate(x))] += q[y]
                for j in range(m):
                    coeff[j] += q[y]*prod(1 if i in O else -1
                                          for k, i in enumerate(x) if (j >> k) & 1)
            assert coeff[0] == sum(q)
            for mask, sign in enumerate(signs):
                assert dot(sign, coeff) == m*masses[mask]
                second[mask] += weight*coeff[mask]**2
            assert dot(coeff, coeff) == m*dot(masses, masses)
            heavy = [p for p in masses if 4*m*p >= 3*sum(q)]
            assert 4*sum(heavy) >= sum(q)
            assert 16*len(heavy)*dot(masses, masses) >= sum(q)**2
            counts["lists"] += 1
            counts["Walsh words"] += m
        for j in range(m):
            degree = j.bit_count()
            assert F(second[j], sum(w)**h * sum(q)**2) == sum(
                q[y]*q[z]*inner[y][z]**degree for y in range(len(q))
                for z in range(len(q))) / sum(q)**2
            counts["Walsh moments"] += 1


def system(name, w, sets, q, t, th, cap=None, power=2):
    """Check (1)-(3), (7) and the Walsh formulas for a finite row system."""
    W, R = sum(w), sum(q)
    r, s = th.numerator, th.denominator
    ys = range(len(sets))
    X = list(product(range(len(w)), repeat=t))
    wx = [prod(w[i] for i in x) for x in X]
    A = [sum(w[i] for i in O) for O in sets]
    assert min(q) > 0
    if power == 2:
        assert min(A)*(s-r)**2 >= W*r*r
    else:
        for a in A:
            extension_cap(F(a, W), th, power)
    Q = [[wt*int(all(i in O for i in x)) for wt, x in zip(wx, X)] for O in sets]
    if cap is None:
        # A nonproduct tilt with zeros. In the extension keep K1 near one
        # so that the comparison with K1^63 is still informative.
        offset = 0 if power == 2 else 10000
        P = Q if t == 1 else [
            [wt*(offset + ((j+2*y) % 5)**2) for j, wt in enumerate(Q[y])] for y in ys]
    else:
        P, H = cap
    totals = list(map(sum, P))
    assert min(totals) > 0 and list(map(sum, Q)) == [a**t for a in A]
    K1 = max(F(a**t * p, total*u) for a, total, row, inputs in zip(A, totals, P, Q)
             for p, u in zip(row, inputs) if u)
    assert all(u or not p for row, inputs in zip(P, Q) for p, u in zip(row, inputs))
    den = lcm(*totals)
    mix = [sum(q[y]*P[y][j]*(den//totals[y]) for y in ys) for j in range(len(X))]
    K2 = max(F(v*W**t, wt*den*R) for v, wt in zip(mix, wx))
    integral_cap = K1**(power-1)
    K = integral_cap*K2
    assert min(K1, K2) >= 1
    if cap is not None:
        assert K1 <= 2*H and K2 <= 4*H
    assert all(v <= wt*den*R*s**t*K2 for v, wt in zip(refresh(mix, w, t, th), wx))
    L = []
    ratios = []
    for a, O, p, u in zip(A, sets, P, Q):
        base, tilted = refresh(u, w, t, th), refresh(p, w, t, th)
        assert sum(base) == (a*s*W)**t and sum(tilted) == sum(p)*(s*W)**t
        assert min(tilted) > 0
        # The denominator of this row of L is (s*a)^t.
        values = [prod((s-r)*a + r*W*(i in O) for i in x) for x in X]
        assert base == [v*wt for v, wt in zip(values, wx)]
        L.append(values)
        ratios.append(sum(F(b*b, d) for b, d in zip(base, tilted))
                      * F(sum(tilted), sum(base)**2))
        assert ratios[-1] <= integral_cap                            # (7)
        counts["(7)", power] += 1
    U = [[W*(i in O)-a for i in range(len(w))] for O, a in zip(sets, A)]
    assert all(dot(w, u) == 0 for u in U)
    rho = [[F(sum(wi*x*y for wi, x, y in zip(w, u, v)), W*a*b)
            for v, b in zip(U, A)] for u, a in zip(U, A)]
    inner = [[F(sum(wi*(2*(i in O)-1)*(2*(i in T)-1) for i, wi in enumerate(w)), W)
              for T in sets] for O in sets]
    G = [[F(0) for z in ys] for y in ys]
    for j in range(t+1):
        tuples = list(product(range(len(w)), repeat=j))
        weights = [prod(w[i] for i in x) for x in tuples]
        tensor = [[prod(u[i] for i in x) for x in tuples] for u in U]
        for y in ys:
            for z in range(y+1):
                moment = F(sum(d*v*b for d, v, b in zip(weights, tensor[y], tensor[z])),
                           (W*A[y]*A[z])**j)
                assert moment == rho[y][z]**j
                G[y][z] += comb(t, j)*th**(2*j)*moment
                G[z][y] = G[y][z]
        if j and j % 2 == 0:
            avg = sum(q[y]*q[z]*rho[y][z]**j for y in ys for z in ys)/R**2
            assert avg*comb(t, j)*th**(2*j) <= K-1                    # (3)
            counts["(3)", power] += 1
    for y in ys:
        for z in range(y+1):
            gram = F(sum(d*v*b for d, v, b in zip(wx, L[y], L[z])),
                     (W*s*s*A[y]*A[z])**t)
            assert gram == G[y][z] == (1+th**2*rho[y][z])**t
            assert inner[y][z]*W**2 == 4*A[y]*A[z]*rho[y][z] + (2*A[y]-W)*(2*A[z]-W)
            counts["Gram entries"] += 1
    psd(G)
    # Quadratic form on arbitrary real g, multiplied by R^2.
    psd([[K*R*q[y]*(y == z)-q[y]*q[z]*G[y][z] for z in ys] for y in ys])
    counts["(2) systems", power] += 1
    walsh(w, sets, q, t, inner)
    # Round up only for display. Tests above use exact fractions.
    upper = -((-10000*max(ratios)) // integral_cap)
    print(f"  {name}: t={t}, rows={len(q)}, theta={th}, K1={K1}, K2={K2}, "
          f"max integral/cap <= {upper}/10000")


def winners(name, w, sets, t, th, b):
    """Use a uniform common winner per tuple; then restrict to G."""
    M, W = len(sets), sum(w)
    X = list(product(range(len(w)), repeat=t))
    common = [[y for y, O in enumerate(sets) if all(i in O for i in x)] for x in X]
    m0 = min(map(len, common))
    assert m0 >= 1
    H = M*b**t/m0
    scale = lcm(*set(map(len, common)))
    p = [[0]*len(X) for _ in sets]
    for j, (x, D) in enumerate(zip(X, common)):
        for y in D:
            p[y][j] = prod(w[i] for i in x)*(scale//len(D))
    q0 = [F(sum(row), W**t*scale) for row in p]
    assert sum(q0) == 1
    G = [y for y in range(M) if q0[y]*2*M >= 1]
    assert 2*sum(q0[y] for y in G) >= 1 and 2*H*len(G) >= M
    assert F(M-len(G), M)*(H-F(1, 2)) <= H-1
    for y, O in enumerate(sets):
        a = F(sum(w[i] for i in O), W)
        assert q0[y] <= a**t/m0 <= H/M
        if y in G:
            assert 2*H*a**t >= b**t and 4*H*len(G)*q0[y] >= 1
    print(f"  {name}: {len(X)} lists, m0={m0}, H={H}, |G|={len(G)}/{M}")
    system(name, w, [sets[y] for y in G], [1]*len(G), t, th, ([p[y] for y in G], H))


def main():
    reverse_grid()
    print("Systems with sharp density caps on the given data")
    system("equality", (1, 2), [{0, 1}]*2, [1, 3], 1, F(1, 2))
    system("weighted", (1, 3, 5), [{0, 1}, {1, 2}, {0, 2}, {0, 1, 2}],
           [1, 2, 4, 3], 3, F(2, 5))
    system("extension p=1/64", (1, 1, 1, 1), [{0, 1}, {1, 2}, {2, 3}, {3, 0}],
           [1, 2, 4, 3], 4, F(3, 5), power=64)
    winners("restricted", (1, 3, 4), [{0, 1}, {1, 2}, {0, 2}, {2}, {0}],
            2, F(2, 5), F(7, 8))
    for p, t in ((3, 1), (7, 2), (11, 2), (19, 3)):
        residues = {j*j % p for j in range(1, p)}
        sets = [{(y+d) % p for d in residues} for y in range(p)]
        assert all((i in sets[j]) + (j in sets[i]) == (i != j)
                   for i in range(p) for j in range(p))
        winners(f"Paley({p})", [1]*p, sets, t, F(1, 3) if p < 11 else F(2, 5), F(1, 2))
    print("Totals for systems (Walsh tested at each 1 <= h <= t)")
    for key in ("(2) systems", "(3)", "(7)"):
        print(f"  {key}: {counts[key, 2]} original + {counts[key, 64]} extension")
    for key in ("PSD", "Gram entries", "lists", "Walsh words", "Walsh moments"):
        print(f"  {key}: {counts[key]}")
    print("PASS. Finite instances only; no asymptotic conclusion or bound on f(n) is inferred.")


if __name__ == "__main__":
    main()
