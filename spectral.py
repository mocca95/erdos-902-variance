"""Finite tests for the spectral bound. Python 3.10+ without -O."""
from collections import defaultdict
from fractions import Fraction as Q
from itertools import product
from math import fsum, log, sqrt

if not __debug__:
    raise RuntimeError("Run with assertions enabled")

V = range(7)
A = Q(3, 7)
B = log(7/4)
EPS = 1e-10
BITS = (0, 1)


def win(y, x):
    return (x-y) % 7 in (1, 2, 4)


def kl_uniform(law, size):
    assert sum(law.values()) == 1
    return fsum(float(p)*log(float(p*size)) for p in law.values() if p)


def normalize(law):
    z = sum(law.values())
    return {k: v/z for k, v in law.items() if v}


def dot(v, w):
    return sum(a*b for a, b in zip(v, w))


def apply(matrix, v):
    return [dot(row, v) for row in matrix]


def inverse(matrix):
    m = [row+[Q(i == j) for j in V] for i, row in enumerate(matrix)]
    for j in V:
        m[j] = [x/m[j][j] for x in m[j]]
        for i in V:
            if i != j:
                m[i] = [x-m[i][j]*y for x, y in zip(m[i], m[j])]
    assert all(m[i][j] == (i == j) for i in V for j in V)
    return [row[7:] for row in m]


def samples():
    # Conditional laws given the uniform common winner.
    laws = [defaultdict(Q) for _ in V]
    for x, z in product(V, repeat=2):
        ys = [y for y in V if win(y, x) and win(y, z)]
        assert len(ys) == (3 if x == z else 1)
        for y in ys:
            laws[y][x, z] += Q(1, 7*len(ys))
    assert all(sum(law.values()) == 1 for law in laws)
    # Masks retain the sample with probability a_y min(1,Q_y/R).
    obs, costs = [], []
    for y, law in enumerate(laws):
        out = defaultdict(Q)
        first = defaultdict(Q)
        for (x, z), p in law.items():
            first[x] += p
        for (x, z), p in law.items():
            c1 = A*min(1, Q(1, 3)/first[x])
            c2 = A*min(1, Q(1, 3)*first[x]/p)
            assert c1 == A and c2 == (A if x == z else Q(1, 3))
            for w, v in product(BITS, repeat=2):
                out[x, w, z, v] = p*(c1 if w else 1-c1)*(c2 if v else 1-c2)
        assert sum(out.values()) == 1
        obs.append(out)
        costs.append(kl_uniform(law, 9)+2/7)
    return obs, costs


def signal(law):
    # The vectors Z and b in the proof, divided by sqrt(7).
    return [sum(2*w*p for (x, w), p in law.items() if x == j)-Q(1, 7) for j in V]


def moments(law):
    first = defaultdict(Q)
    next_law = defaultdict(lambda: defaultdict(Q))
    for (x, w, z, v), p in law.items():
        first[x, w] += p
        next_law[x, w][z, v] += p
    post = {k: normalize(d) for k, d in next_law.items()}
    for d in [first]+list(post.values()):
        assert all(4*7*d.get((x, 1), 0) <= 4 for x in V)
    return first, post


def label(ys, obs, costs, diag):
    # Row law ys conditional on one label.
    signs = [[diag if x == y else 2*win(y, x)-1 for x in V] for y in V]
    c = [[sum(p*signs[y][i]*signs[y][j]/7 for y, p in ys.items())
          for j in V] for i in V]
    inv = inverse([[2*c[i][j]+(i == j) for j in V] for i in V])
    hmat = [[(i == j)-inv[i][j] for j in V] for i in V]
    tau = sum(dot(row, row) for row in hmat)
    gamma = sum(dot(row, other) for row, other in zip(c, hmat))
    assert 0 <= tau <= 2*gamma
    assert all(hmat[i][j] == 2*(c[i][j]-dot(c[i], hmat[j])) for i, j in product(V, repeat=2))
    mix = defaultdict(Q)
    for y, p in ys.items():
        for k, q in obs[y].items():
            mix[k] += p*q
    k0 = kl_uniform(mix, 196)
    k1 = fsum(float(p)*costs[y] for y, p in ys.items())
    first, post = moments(mix)
    assert abs(k0-kl_uniform(first, 14)-fsum(
        float(first[k])*kl_uniform(post[k], 14) for k in first)) <= EPS
    for d in [first]+list(post.values()):
        n = signal(d)
        assert 7*dot(n, n) <= 12*kl_uniform(d, 14)+EPS
    left = right = norm = Q()
    for y, p in ys.items():
        b = [Q(s, 7) for s in signs[y]]
        fy, ry = moments(obs[y])
        for k, q in fy.items():
            n, m = signal(post[k]), signal(ry[k])
            err = [a-v for a, v in zip(m, b)]
            hh = apply(hmat, signal({k: Q(1)}))
            left += 7*p*q*dot(hh, b)
            right += 7*p*q*dot(hh, [a-v for a, v in zip(n, err)])
            norm += 7*p*q*dot(hh, hh)
    assert left == right
    assert left >= float(gamma)-sqrt(12*float(gamma)*k1)-EPS
    assert sqrt(norm) <= sqrt(12*k0)+2*sqrt(tau)+EPS
    assert left <= sqrt(24*(k0+k1)*float(norm))+EPS
    assert 2*gamma <= 4000*(k0+k1)+EPS
    return 2*gamma, k0, k1


def run(name, channel):
    obs, costs = samples()
    labels = defaultdict(dict)
    for y in V:
        assert sum(channel(y).values()) == 1
        for u, p in channel(y).items():
            labels[u][y] = Q(p, 7)
    info = fsum(float(p)*log(float(7*p/sum(d.values())))
                for d in labels.values() for p in d.values())
    vals = []
    for diag in (-1, 0, 1):
        acc, k0, k1 = Q(), 0., 0.
        for law in labels.values():
            mass = sum(law.values())
            tval, d0, d1 = label(normalize(law), obs, costs, diag)
            acc += mass*tval
            k0 += float(mass)*d0
            k1 += float(mass)*d1
        assert k1+Q(1, 98) <= B+EPS
        assert k0+k1 <= 8*B+info+EPS
        vals.append(f"{float(acc):.8f}")
    print(f"{name:10} {info:.8f} {k0:.8f} {k1:.8f}", *vals)


def doubling():
    """Check the spectral-test limitation using exact integer arithmetic."""
    mat = [[0]]
    for _ in range(7):
        m = len(mat)
        upper = [row+[x+(i == j) for j, x in enumerate(row)]
                 for i, row in enumerate(mat)]
        lower = [[x-(i == j) for j, x in enumerate(row)]+[-x for x in row]
                 for i, row in enumerate(mat)]
        mat = upper+lower
        r = 2*m
        assert all(mat[0][j] == 1 for j in range(1, r))
        for i, j in product(range(r), repeat=2):
            assert mat[i][j] == -mat[j][i]
            assert abs(mat[i][j]) == int(i != j)
            assert dot(mat[i], mat[j]) == (r-1)*(i == j)
        if r < 8:
            continue
        masks = [sum((mat[i][j] == 1) << i for i in range(1, r)) for j in range(r)]
        assert all((masks[i] & masks[j]).bit_count() == (r-4)//4
                   for i in range(1, r) for j in range(1, i))
        assert not (masks[1] & masks[m] & masks[m+1])
    print("Doubling through order", r, "and uncovered triples after deletion")


if __name__ == "__main__":
    doubling()
    print("Paley 7, t = 2")
    print("label      I          K0         K1         T(-1)      T(0)       T(+1)")
    run("constant", lambda y: {0: 1})
    run("three", lambda y: {y % 3: 1})
    run("noisy", lambda y: {y % 2: Q(3, 4), 1-y % 2: Q(1, 4)})
    run("identity", lambda y: {y: 1})
