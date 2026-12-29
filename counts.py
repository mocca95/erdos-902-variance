"""Finite comparisons for counts.md. Run under Python 3.10+ without -O."""
from collections import defaultdict
from fractions import Fraction as Q
from itertools import product
from math import exp, fsum, lgamma, log, sqrt

if not __debug__:
    raise RuntimeError("Run with assertions enabled")

V = range(7)
TOL = 1e-10
K0 = 10**7
# Two inputs, at least one common predecessor in Paley 7.
MU = 1
B = log(7/4)
ETA = 1-log(5/2)


def win(y, x):
    return int((x-y) % 7 in (1, 2, 4))


def kl(law, intensities):
    """KL to independent Poisson reference coordinates."""
    assert abs(sum(law.values())-1) <= TOL
    terms = []
    for vec, mass in law.items():
        assert len(vec) == len(intensities)
        if mass == 0:
            continue
        assert mass > 0
        score = log(mass)
        for k, lam in zip(vec, intensities):
            assert lam > 0 or (lam == 0 and k == 0)
            if lam:
                score += lam-k*log(lam)+lgamma(k+1)
        terms.append(float(mass)*score)
    value = fsum(terms)
    assert value >= -TOL
    return max(0.0, value)


def one(law, mean):
    return kl({(k,): p for k, p in law.items()}, [mean])


def mix(laws, weights):
    assert len(laws) == len(weights)
    out = defaultdict(Q)
    for law, w in zip(laws, weights):
        for k, p in law.items():
            out[k] += w*p
    return out


def single(lam, means, laws, weights):
    """Check (6) and intermediate estimates used in its two cases."""
    assert all(0 <= m <= 2*lam+TOL for m in means)
    marginal = mix(laws, weights)
    cost0 = one(marginal, lam)
    cost1 = fsum(float(w)*one(p, m) for w, p, m in zip(weights, laws, means))
    d = cost0+cost1
    z = float(sum(w*(m-lam)**2 for w, m in zip(weights, means))/lam)
    if lam <= 1:
        assert z*z <= 136*d+TOL
    else:
        def poisson_f(m):
            # For m <= 32 the terms beyond 199 are negligible at this tolerance.
            a = exp(-m)
            vals = []
            for k in range(200):
                vals.append(a*(sqrt(k)-sqrt(lam))**2)
                a *= m/(k+1)
            return fsum(vals)

        for law, m in zip(laws+[marginal], means+[lam]):
            D = one(law, m)
            diff = fsum(float(p)*(sqrt(k)-sqrt(lam))**2 for k, p in law.items())
            err = abs(diff-poisson_f(m))
            assert err <= 8*sqrt(D)+4*D+24*abs(sqrt(m)-sqrt(lam))*sqrt(D)+TOL
        gap = fsum(float(w)*poisson_f(m) for w, m in zip(weights, means))-poisson_f(lam)
        assert gap >= z/32-10*sqrt(d)-4*d-TOL
        assert gap <= 16*sqrt(d)+4*d+24*sqrt(z*d)+TOL
        assert z <= 1664*sqrt(d)+590336*d+TOL
    score = z*z/(1+z)
    assert score <= K0*d+TOL
    return score, cost0, cost1


def paley():
    """Conditional prefix laws given the uniformly selected common winner."""
    laws = [defaultdict(Q) for _ in V]
    for x, z in product(V, repeat=2):
        winners = [y for y in V if win(y, x) and win(y, z)]
        assert len(winners) == (3 if x == z else 1)
        for y in winners:
            for k, nk in enumerate([2, 2, 1]):
                # Poisson(1) conditioned to be <= 2 gives probabilities nk/5.
                laws[y][(x, z)[:k]] += Q(nk, 5*7*len(winners))
    assert all(sum(a.values()) == 1 for a in laws)
    return laws


def marked(law, marks, d):
    out = defaultdict(Q)
    for xs, w in law.items():
        for choices in product(*(marks[x] for x in xs)):
            freq = [0]*d
            p = w
            for j, q in choices:
                freq[j] += 1
                p *= q
            out[tuple(freq)] += p
    assert sum(out.values()) == 1
    return out


def projection(law, c):
    out = defaultdict(Q)
    for vec, p in law.items():
        out[vec[c]] += p
    return out

def test(name, tag, erase):
    groups = defaultdict(list)
    for y in V:
        groups[tag(y)].append(y)
    info = fsum(len(ys)/7*log(7/len(ys)) for ys in groups.values())
    raw = paley()
    identity = [[(x, Q(1))] for x in V]
    base = [marked(p, identity, len(V)) for p in raw]
    joint0 = joint1 = joint_c0 = joint_c1 = cost0 = cost1 = score = adv = classes = 0.0
    for ys in groups.values():
        u = Q(len(ys), 7)
        ws = [Q(1, len(ys))]*len(ys)
        joint0 += u*kl(mix([base[y] for y in ys], ws), [Q(1, 7)]*7)
        joint1 += fsum(kl(base[y], [Q(2*win(y, x), 7) for x in V])/7 for y in ys)
        # Exact classification and a noisy channel erasing one in four marks.
        signatures = [tuple(win(y, x) for y in ys) for x in V]
        codes = sorted(set(signatures))
        d = len(codes)+int(erase > 0)
        classes += float(u*d)
        marks = [[(codes.index(row), 1-erase)] for row in signatures]
        if erase:
            for choices in marks:
                choices.append((d-1, erase))
        mass = [sum(dict(options).get(j, Q(0))/7 for options in marks) for j in range(d)]
        rates = [[sum(Q(2*win(y, x), 7)*dict(marks[x]).get(j, Q(0)) for x in V)
                  for j in range(d)] for y in ys]
        laws = [marked(raw[y], marks, d) for y in ys]
        joint_c0 += u*kl(mix(laws, ws), mass)
        joint_c1 += fsum(kl(p, r)/7 for p, r in zip(laws, rates))
        for j, lam in enumerate(mass):
            means = [r[j] for r in rates]
            vals = [projection(p, j) for p in laws]
            h, a, b = single(lam, means, vals, ws)
            score += u*h
            cost0 += u*a
            cost1 += u*b
            adv += float(u*sum(w*abs(m-lam) for w, m in zip(ws, means))/2)

    assert cost0 <= joint_c0+TOL <= joint0+2*TOL <= ETA+info+3*TOL
    assert cost1 <= joint_c1+TOL <= joint1+2*TOL <= ETA+B+3*TOL
    budget = B+info+2*ETA
    assert (classes+MU)*budget >= 16*adv**4*MU**2/K0-TOL
    assert 16*adv**4*MU**2 <= (classes+MU)*score+TOL
    assert abs(adv-(1-erase)/2-erase/14) < TOL
    print(f"{name:9s} {str(erase):>5s} {classes:8.5f} {adv:9.6f} {score:10.7f}"
          f" {cost0+cost1:10.7f} {joint_c0+joint_c1:10.7f} {joint0+joint1:10.7f}"
          f" {budget:10.7f}")


def grid():
    # Finite laws obtained by truncating Poisson distributions with changed
    # intensities. The nominal means range from zero to 2*lambda.
    total = 0
    for lam, contrast, w, tilt in product(
            [1/32, 1/5, 1/2, 1, 2, 4, 8, 16], [0, .1, .6, 1],
            [.2, .5, .8], [.5, 1, 1.5]):
        means = [lam*(1-contrast), lam*(1+contrast)]
        laws = []
        for m in means:
            a = 1.0
            raw = {}
            for k in range(90):
                raw[k] = a
                a *= tilt*m/(k+1)
            norm = fsum(raw.values())
            laws.append({k: p/norm for k, p in raw.items()})
        single(lam, means, laws, [w, 1-w])
        total += 1
    print("Additional single-count tests", total)


if __name__ == "__main__":
    print("Paley 7, t = 2, minimum multiplicity 1, Poisson mean 1")
    print("Natural logarithms, tolerance", TOL)
    print("Label     erase  classes advantage      score    one-dim      joint   original     budget")
    for erasure in (Q(0), Q(1, 4)):
        for label, fn in (("constant", lambda y: 0), ("mod 3", lambda y: y % 3),
                          ("identity", lambda y: y)):
            test(label, fn, erasure)
    grid()
