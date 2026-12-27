"""Finite diagnostics for strategy, equilibrium and rank. No external packages.

Integer and fractional arithmetic except for the entropy and logarithmic drift
checks. The proofs of the asymptotic statements do not use this script.
"""
from collections import Counter
from fractions import Fraction as Q
from itertools import combinations as choose, product
from math import fsum, log


def require(condition):
    if not condition:
        raise ArithmeticError("failed finite diagnostic")


def paley(order, n):
    """Enumerate sets and an independent path of t=n-1 targets with replacement."""
    V = range(order)
    squares = {i*i % order for i in range(1, order)}
    D = [sum(1 << x for x in V if (y-x) % order in squares) for y in V]
    full = (1 << order)-1
    require(all(((D[x] >> y) ^ (D[y] >> x)) & 1 for x, y in choose(V, 2)))

    def common(xs):
        mask = full
        for x in xs:
            mask &= D[x]
        return mask

    minima = [min(common(S).bit_count() for S in choose(V, k)) for k in range(1, n+1)]
    require(minima[-1] >= 1)
    t, m = n-1, minima[-2]
    # For these regular tournaments the uniform law allows c = 1 directly.
    B = log(order / (m * 2**t))
    a = Q(order-1, 2*order)
    counts, stages = Counter({full: 1}), []
    for k in range(t):
        nxt, ratios = Counter(), Counter()
        for R, mult in counts.items():
            r = R.bit_count()
            z = r * a**(t-k)
            for delta in [Q(0), Q(1, 2)]:
                allowed = sum((R & ~v).bit_count() <= delta*m for v in D)
                mass = Q(allowed, order)
                strong = (1+mass)**(t-k) - delta*(t-k)*mass
                require(z >= m * strong >= m * (1+(1-delta)*mass)**(t-k))
            # The local corollary at tau=1/3, using its rational threshold.
            theta = Q(4, 27)*Q(m*2**(t-k), r)**3
            mass = Q(sum((R & ~v).bit_count() <= theta*r for v in D), order)
            require(z >= m * (1 + mass/3)**(t-k))
            for v in D:
                T = R & v
                nxt[T] += mult
                ratios[r, T.bit_count()] += mult
        require(sum(nxt.values()) == order**(k+1))
        stages.append(fsum(c*(2*j/i-1-log(2*j/i)) for (i,j),c in ratios.items()) / order**(k+1))
        counts = nxt
    require(fsum(stages) <= B+1e-12)

    # Count the weights of the uniform selector, by denominator.
    total, weights = order**t, [Counter() for x in V]
    sizes = Counter()
    for R, c in counts.items():
        l = R.bit_count()
        sizes[l] += c
        while R:
            x = (R & -R).bit_length()-1
            weights[x][l] += c
            R &= R-1
    require(all(sum(Q(c, l*total) for l,c in w.items()) == Q(1, order) for w in weights))
    gain = fsum(c*log(l/m) for l,c in sizes.items()) / total
    div = fsum(c*log(float(order*a**t/l)) for l,c in sizes.items()) / total
    require(abs(gain + div - B - t*log(2*float(a))) < 1e-12)
    print(f"Paley {order}: minima {minima}, {total} paths, drift {fsum(stages):.7f}, "
          f"log size gain {gain:.7f}, conditional KL {div:.7f}")


def twin():
    """A nonregular example in which the strict and tolerant tests differ."""
    squares = {i*i % 67 for i in range(1, 67)}
    V = range(68)

    def beats(y, x):
        if y % 67 == x % 67:
            return y == 0 and x == 67
        return (x-y) % 67 in squares

    sets = [{y for y in V if beats(y, x)} for x in V]
    m = min(len(sets[a] & sets[b] & sets[c]) for a, b, c in choose(V, 3))
    require(m == 6)
    R = sets[67]
    z = sum(Q(sum(beats(y, x) for x in V), 68)**2 for y in R)
    require(z == Q(17, 2))
    theta = Q(4, 27)*Q(4*m, len(R))**3
    counts = [sum(len(R-S) <= limit for S in sets)
              for limit in (0, Q(m, 2), theta*len(R))]
    require(counts == [1, 2, 2])
    mass = Q(counts[1], 68)
    require(z >= m*((1+mass)**2-mass))
    require(z >= m*(1+Q(counts[2], 3*68))**2)
    print(f"Paley 67 with twin, prefix (67,): closure sizes {counts}, moment {z}")


def orders():
    """Path identity for pairs of teams, including nonuniform rational weights."""
    cases = 0
    for m, n in product(range(1, 7), repeat=2):
        for choices in choose(range(m+n), m):
            u = v = lhs = error = Q(0)
            i = j = 0
            for place in range(m+n):
                old = u-v
                if place in choices:
                    i += 1
                    step = Q(2*i, m*(m+1))
                    lhs += step*(v-Q(1, 2))**2
                    u += step
                else:
                    j += 1
                    step = Q(2*j, n*(n+1))
                    lhs += step*(u-Q(1, 2))**2
                    v += step
                new = u-v
                error += step * (old**2+old*new+new**2)/3
            require(u == v == 1 and lhs == Q(1, 6)+error/2)
            cases += 1
    require(12*Q(9, 128)**2+Q(9, 128)+Q(1, 8)+Q(2, 3)*Q(1091, 1000) < 1)
    require(1091**8 > 2*1000**8)
    print(f"Cross-team orders: {cases} exact nonuniform paths and the 1/8 margin")


def parity(x):
    return x.bit_count() & 1


def fourier(q):
    """Use a circuit of q+1 labels, second components 0,...,0,all ones.

    The only nonempty relation without repeated labels uses all labels.
    Its second sum has weight q+1. Use the q unit vectors
    as a basis with a shortest-expression lift in the quotient. Compute the
    expected union by both Fourier weighting and uniform sublists.
    """
    N = 2**q
    labels = [(1 << j, 0) for j in range(q)] + [(N-1, 1)]
    # For q>=7 use four reserved vectors. This tests the identities,\n    # not the greedy rule choosing when to reserve a list.
    h = 4 if q >= 7 else 0
    mask = N-(1 << h)
    lift = [int(2*(x & mask).bit_count() > q-h+1) for x in range(N)]
    k = max(3, (q-h+1)//2)
    require(all(lift[x ^ (1 << j)] == lift[x] for x in range(N) for j in range(h)))
    spectra = [sum(1-2*(lift[x]^parity(x & l)) for x in range(N))**2 for l in range(N)]
    require(sum(spectra) == N*N)
    for t in range(N):
        require(sum(s for l, s in enumerate(spectra) if parity(l & t))
                == N*sum(lift[x] ^ lift[x ^ t] for x in range(N)))
    errors = Counter()
    for l, w in enumerate(spectra):
        if w:
            err = sum(1 << i for i,(t,z) in enumerate(labels) if parity(t & l) != z)
            errors[err] += w
    masks = range(1 << (q+1))
    odd = [sum(w for e,w in errors.items() if parity(e & A)) for A in masks]
    for A in masks:
        mass = sum(w for e,w in errors.items() if e & A)
        B, subsum = A, 0
        while B:
            subsum += odd[B]
            B = (B-1) & A
        require((mass << A.bit_count()) == 2*subsum)
        require((q+1)*mass <= (A.bit_count()+4*k+h)*N*N)
    print(f"Binary circuit q={q}: {len(masks)} subfamilies, {h} reserved, {len(errors)} error masks")


def unit_labels():
    """Test a non-vacuous union bound and the greedy step of the sparsity lemma.

    Pair each nonzero four-bit t with a different unit vector e_t. Use the
    one-term lift for nonzero x. A relation of length l has weight at most l.
    """
    N, k = 16, 3
    coords = range(1, N)
    weights = []
    for j in coords:
        row = [sum(1-2*((x == j)^parity(x & a)) for x in range(N))**2 for a in range(N)]
        require(sum(row) == N*N)
        weights.append(row)

    def cost(A):
        numerator = sum(w for j, row in enumerate(weights, 1)
                        for a, w in enumerate(row)
                        if any(parity(a & t) != (j == t) for t in A))
        return Q(numerator, N*N)

    cases = 0
    for size in (1, 2):
        for A in choose(coords, size):
            require(cost(A) <= size+4*k < len(coords))
            cases += 1
    chosen, value = [], Q(0)
    for t in coords:
        new = cost(chosen+[t])
        if new-value > 2:
            chosen.append(t)
            value = new
    require(all(cost(chosen+[t])-value <= 2 for t in coords))
    require(value <= len(chosen)+4*k)
    print(f"Unit labels: {cases} non-vacuous union tests, greedy length {len(chosen)}, expected union {value}")


if __name__ == "__main__":
    for order, n in ((7, 2), (19, 3), (67, 4)):
        paley(order, n)
    twin()
    orders()
    unit_labels()
    for q in range(3, 10):
        fourier(q)
