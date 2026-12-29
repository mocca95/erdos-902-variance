"""Finite tests of grouped sampling, fourth moments and matrix multipliers."""
from collections import defaultdict
from itertools import product
from math import comb, fsum, log, sqrt

if not __debug__:
    raise RuntimeError("Run with assertions enabled")

TOL = 1e-10
TWO = range(2)
V = range(7)


def close(x, y):
    assert abs(x-y) <= TOL*(1+max(abs(x), abs(y))), (x, y)


def complementary(a):
    return tuple(tuple(1-a[y][x] for y in TWO) for x in TWO)


def multiplier(a, p, q):
    """Solve the constrained maximization for a positive 2 by 2 matrix."""
    b = complementary(a)
    lo, hi = 0., 1.
    for _ in range(52):
        z = (lo+hi)/2
        derivative = q[0]/z-q[1]/(1-z)
        derivative += sum(p[y]*(b[0][y]-b[1][y]) /
                          (z*b[0][y]+(1-z)*b[1][y]) for y in TWO)
        if derivative > 0:
            lo = z
        else:
            hi = z
    z = (lo+hi)/2
    w = (z/q[0], (1-z)/q[1])
    v = tuple(.5/(z*b[0][y]+(1-z)*b[1][y]) for y in TWO)
    return w, v


def schedule(t):
    counts = {j: t//(j*2**j) for j in range(2, t.bit_length()+1)
              if j*2**j <= t}
    counts[1] = t-sum(j*c for j, c in counts.items())
    assert sum(j*c for j, c in counts.items()) == t
    assert sum(c*j*j*2**(j/4) for j, c in counts.items()) <= 4*t
    return counts


def matrix_side(a, p, q, w, v, counts):
    t = sum(j*c for j, c in counts.items())
    assert min(*w, *v) >= .5-TOL
    assert sum(q[x]*w[x] for x in TWO) <= 1+TOL
    r = tuple(sum(2*q[x]*w[x]*a[y][x] for x in TWO) for y in TWO)
    for y in TWO:
        close(v[y]*(2-r[y]), 1)
    f = excess = 0.
    log_w = sum(q[x]*log(w[x]) for x in TWO)
    log_v = sum(p[y]*log(v[y]) for y in TWO)
    for j, c in counts.items():
        first = first_log = 0.
        for k in range(j+1):
            mass = comb(j, k)*q[0]**k*q[1]**(j-k)
            h = sum(p[y]*(2*a[y][0])**k*(2*a[y][1])**(j-k) for y in TWO)
            first_log += mass*log(h)
            first += mass*h*w[0]**k*w[1]**(j-k)
        close(first, sum(p[y]*r[y]**j for y in TWO))
        f += first_log*c/t
        excess += (first-1)*c/t
    assert f+log_w <= excess+TOL
    assert excess <= log_v+TOL
    return f


def matrix_test():
    counts = schedule(512)
    tested = switched = 0
    for entries in product((.1, .4, .5, .75, .9), repeat=4):
        a = entries[:2], entries[2:]
        b = complementary(a)
        for t, u in ((.5, .5), (.08, .3), (.25, .92)):
            p, q = (t, 1-t), (u, 1-u)
            w, v = multiplier(a, p, q)
            if sum(p[y]*v[y] for y in TWO) > 1+TOL:
                v, w = multiplier(b, q, p)
                switched += 1
            lhs = matrix_side(a, p, q, w, v, counts)
            rhs = matrix_side(b, q, p, v, w, counts)
            assert lhs+rhs <= TOL
            tested += 1
    print("Complementary matrix tests", tested, "reversed optimizations", switched)


def sign(y, x):
    return 0 if y == x else 1 if (x-y) % 7 in (1, 2, 4) else -1


def moments(teams):
    h1 = h2 = u = c4 = m1 = m2 = 0.
    for ti, tl in product(teams, repeat=2):
        a = {x: fsum(py*sign(y, x) for y, py in ti) for x, _ in tl}
        for (x, px), (z, pz) in product(tl, repeat=2):
            weight = px*pz/49
            c = fsum(py*sign(y, x)*sign(y, z) for y, py in ti)
            pair = fsum(py*(1+sign(y, x))*(1+sign(y, z)) for y, py in ti)
            close(pair-1, a[x]+a[z]+c)
            m1 += weight*(1+a[x])
            m2 += weight*pair
            h1 += weight*(sqrt(1+a[x])-1)**2
            h2 += weight*(sqrt(pair)-1)**2
            u += weight*a[x]**2
            c4 += weight*c**2
    close(m1, 1)
    close(m2, 1+u)
    assert u <= 6*h1+TOL
    assert c4 <= 9*h2+12*h1+TOL
    return h1, h2, u, c4


def kl(joint, ref):
    return fsum(w*log(w/ref[key]) for key, w in joint.items() if w)


def sampling(noise, pairs):
    # Given Y, label it Y+D mod 7. Translation invariance fixes the uniform law.
    teams = [tuple(((i-d) % 7, p) for d, p in noise) for i in V]
    j = 2 if pairs else 1
    obs = []
    for l in V:
        if pairs:
            obs.extend(((l, x, z), px*pz/7)
                       for (x, px), (z, pz) in product(teams[l], repeat=2))
        else:
            obs.extend(((l, x), px/7) for x, px in teams[l])
    close(fsum(f for _, f in obs), 1)
    yg, vg = defaultdict(float), defaultdict(float)
    inputs = (([g], w) for g, w in obs) if pairs else (
        ([g, h], w*u) for (g, w), (h, u) in product(obs, repeat=2))
    ent = 0.
    for groups, prob in inputs:
        winners = [y for y in V if all(sign(y, x) == 1
                                       for g in groups for x in g[1:])]
        assert winners
        ent += prob*log(len(winners))
        for y in winners:
            w = prob/len(winners)
            yg[y, groups[0]] += w
            for d, p in noise:
                vg[(y+d) % 7, groups[0]] += w*p
    ref = {(i, g): f/7 for i in V for g, f in obs}
    for y in V:
        close(sum(yg[y, g] for g, _ in obs), 1/7)
    a, b = kl(yg, ref), kl(vg, ref)
    info = log(7)+fsum(p*log(p) for _, p in noise)
    assert (2//j)*a <= log(7)-ent+TOL
    assert (2//j)*b <= info+TOL
    k = {}
    for i, g in ref:
        k[i, g] = fsum(p*(1+sign(y, g[1]))*
                       ((1+sign(y, g[2])) if pairs else 1)
                       for y, p in teams[i])
    value = fsum(prob*log(k[key]) for key, prob in vg.items() if prob)
    assert a >= b+j*log(2)-value-TOL
    h1, h2, u, c4 = moments(teams)
    for alpha in (1., .5, .125):
        lam = 1/(1+alpha)
        power = fsum(prob*k[key]**lam for key, prob in ref.items())
        assert value <= (b+log(power))/lam+TOL
        bound = (alpha*h2-u) if pairs else 2*alpha*h1
        assert bound <= log(7/4)+alpha*info+TOL
    print("Paley 7, label noise support", len(noise), "group size", j,
          "C %.8f  label cost %.8f" % (c4, max(0., b)))


def main():
    for t in range(1, 10001):
        schedule(t)
    print("Rounded profiles checked", 10000)
    matrix_test()
    for noise in ([(0, 1.)], [(0, .1), (2, .3), (4, .6)],
                  [(i, 1/7) for i in V]):
        for pairs in (False, True):
            sampling(noise, pairs)


if __name__ == "__main__":
    main()
