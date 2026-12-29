"""Rational comparisons and finite tests for rare guard exceptions. Python 3.10+."""
from fractions import Fraction as F
from functools import lru_cache
from itertools import combinations_with_replacement, product
from math import prod


@lru_cache(None)
def log_bounds(x):
    """Bound ln(x) by the atanh series on [1,2] and a geometric tail."""
    x = F(x)
    assert x > 0
    if x < 1:
        lo, hi = log_bounds(1/x)
        return -hi, -lo
    if x > 2:
        lo, hi = log_bounds(x/2)
        a, b = log_bounds(2)
        return lo+a, hi+b
    z = (x-1)/(x+1)
    lo = sum(2*z**k/k for k in range(1, 61, 2))
    return lo, lo + 2*z**61/(61*(1-z*z))


def binary_bounds(x):
    vals = [a/b for a in log_bounds(x) for b in log_bounds(2)]
    return min(vals), max(vals)


a, C, D, b, alpha, beta = map(F, (".623", ".42419", ".0028", "4.08", ".7701", ".0001"))
lam, c, rho, delta = (F(1, 10**i) for i in (7, 9, 13, 15))
bias_B, bias_T = F(".0002"), F(1, 10**8)
q_B, q_T = F(".000016"), F(1, 10**9)*delta


def constants():
    lo2, hi2 = log_bounds(2)
    assert C+D == F(".42699")
    assert C > (1-a*a)*hi2 and b > 4*a/(1-a*a)
    assert a+rho < 1 and delta < rho and rho < F(".003")*c
    win, loss = 2*(1-beta), 2*(1-alpha)
    W = (15*log_bounds(win)[0]+log_bounds(loss)[0])/16
    assert W > F(".6")
    assert log_bounds(1-q_B)[0]+F(".09")*log_bounds(1+bias_B)[0] > 0
    assert log_bounds(1-q_T)[0]+delta*min(W, log_bounds(1+bias_T)[0]) > 0
    assert log_bounds(F(".698")/D)[1] < F("9.6")-b and F(".698") > hi2
    kappa_hi = -log_bounds(1-bias_B)[0]
    assert log_bounds(1+q_B)[0] > F(".079")*kappa_hi
    assert F(".079")-F(".042")/F(".6") == F(".009")
    assert F("9.6")/F(".6") == 16

    L, upper = binary_bounds(2*alpha)
    assert F(".6231") < L < upper < 1 and alpha/beta < 2**13
    assert L*(1-delta)-a > 5*lam*13
    assert -2*binary_bounds(1-bias_T)[0] < lam
    assert 1-delta-lam-F(".09") > F(".909")
    assert -binary_bounds((1+max(q_B, q_T))/2)[1] > F(".99")
    assert c < F(".99")*min(4*lam, F(".001"))
    assert F(".7")*F(".908") > a+F(".003")

    eta_hi = -log_bounds(win*loss)[0]/2
    xi_lo = log_bounds(F("1.2"))[0]/2
    gamma_lo = log_bounds(win/loss)[0]/2
    assert eta_hi < F(".042") and xi_lo > F(".091")
    assert gamma_lo > F(".734") and -log_bounds(F(".3"))[0]/2 < F(".83")*gamma_lo
    assert 2*F(".83")+F(".25") == F("1.91")
    assert F(".091")/2 > F(".042")
    # cosh(gamma) >= 1 + gamma^2/2.
    assert log_bounds(1+gamma_lo**2/2)[0] > F(".042")
    for t in range(2, 16):
        for j in (0, F(t, 2)):
            assert F(".091")*j+(F(".734")-F(1, t))*(1-F("1.91")*j/t) > F(".042")*t
    assert F(".091") > F(".734")*F("1.91")/16
    assert F(".734")-log_bounds(F(17, 16))[1] > 16*F(".042")
    print("Rational comparisons passed. Rounded estimates")
    print("L %.9f  W %.9f  eta %.9f  gamma %.9f  xi %.9f" %
          (L, W, eta_hi, gamma_lo, xi_lo))
    print("Main threshold %.9f  total %.9f" % ((1-a*a)*hi2, C+D))


def dot(v, z):
    return (v & z).bit_count() % 2


def guard_games():
    """Average over all 4-bit maps, including dependent reserve directions."""
    maps = list(product(range(4), repeat=4))
    killed = [{z for z in range(1, 4) if not any(dot(r, z) for r in A)} for A in maps]
    assert all(sum(z in K for K in killed) == len(maps)//16 for z in range(1, 4))
    tests = 0
    for t in range(1, 8):
        gains = [(2*(1-beta))**(t-j)*(2*(1-alpha))**j for j in range(t+1)]
        for directions in combinations_with_replacement(range(1, 4), t):
            avg = sum(gains[sum(z in K for z in directions)] for K in killed)/len(maps)
            assert log_bounds(avg)[0] > F(".6")*t
            tests += 1
    print("Guard map averages", tests)


def characters():
    """Compute actual main multipliers over all vectors, with repeated directions."""
    values = range(8)
    directions = range(1, 8)
    tests = strong = 0
    mult = []
    for j in range(3):
        for labels in combinations_with_replacement(directions, j):
            mult.append([2**j*F(".3")**sum(dot(z, v) for z in labels) for v in values])
    for t in range(1, 17):
        powers = [(2*(1-alpha))**(t-i)*(2*(1-beta))**i for i in range(t+1)]
        if t <= 4:
            cases = combinations_with_replacement(directions, t)
        else:
            cases = [tuple((i % m)+1 for i in range(t)) for m in (1, 2, 3, 5, 7)]
        for reserve in cases:
            weights = [sum(dot(z, v) for z in reserve) for v in values]
            X = [t-2*i for i in weights]
            assert sum(X) == 0 and sum(x*x for x in X) >= len(values)*t
            if len(set(reserve)) == t and t in (1, 3) and set(X) == {-1, t}:
                # The two-point comparison in the proof is attained here.
                assert X.count(t)*(t+1) == len(values)
                strong += 1
            base = [powers[i] for i in weights]
            for factor in mult:
                assert sum(x*y for x, y in zip(base, factor)) >= len(values)
                tests += 1
    assert strong > 0
    print("Arithmetic means", tests, "two-point laws", strong)


def tables():
    """Enumerate table outcomes and a separating or nonseparating guard."""
    masses = (3, 7, 7, 3)
    assert F(masses[3], masses[1]+masses[3]) == F(".3")
    checks = 0
    for S in [(1,), (1, 2), (1, 2, 3), (0, 1, 1, 2)]:
        for z, row in product(range(1, 4), range(4)):
            for cut in range(len(S)+2):
                count = 0
                for games in product(range(4), repeat=len(S)):
                    if any(not t & 1 for t in games) or games.count(1) < cut:
                        continue
                    if any(t == 1 and dot(v, z) for t, v in zip(games, S)):
                        continue
                    # One guard with the actual B win probability against a main player.
                    for bits in (1, 3):
                        if not ((bits >> dot(row, z)) & 1):
                            continue
                        weight = (1+q_B)/2 if bits == 3 else (1-q_B)/2
                        count += weight*prod(masses[t] for t in games)
                W = sum(F(7, 10)**sum(mask)*F(3, 10)**(len(S)-sum(mask))
                        for mask in product((0, 1), repeat=len(S)) if sum(mask) >= cut
                        and not any(on and dot(z, v) for v, on in zip(S, mask)))
                assert count/10**len(S) == W*((1+q_B)/2)**dot(row, z)
                assert W <= F(".3")**sum(dot(z, v) for v in S)
                checks += 1
    print("Conditional table and guard checks", checks)


def matrices():
    """In dimension two a guard can complete the span of the target vectors."""
    V = range(4)
    matrices = list(product(V, repeat=2))

    def apply(W, v):
        return dot(W[0], v) + 2*dot(W[1], v)

    def transpose(W):
        return tuple(dot(W[0], i)+2*dot(W[1], i) for i in (1, 2))

    tests = orbits = partial = 0
    for rows in [(), (1,), (2,), (3,), (1, 2), (1, 1)]:
        eligible = [W for W in matrices if all(apply(W, u) == 0 for u in rows)]
        assert len(eligible) >= 2**(4-2*len(rows))
        for teams in product(V, repeat=2):
            separates = all(any(dot(z, v) for v in teams+rows) for z in range(1, 4))
            images = {tuple(apply(W, v) for v in teams) for W in eligible}
            assert (len(images) == len(eligible)) == separates
            orbits += separates
            partial += separates and len(eligible) > 1 and 0 in teams
        for W in eligible:
            T = transpose(W)
            for i, j, x, y in product(V, repeat=4):
                xx, yy = x ^ apply(T, i), y ^ apply(W, j)
                assert dot(j, x) ^ dot(i, y) == dot(j, xx) ^ dot(i, yy)
                assert all(dot(u, x) == dot(u, xx) for u in rows)
                tests += 1
    assert partial > 0
    print("Index comparisons", tests, "free actions", orbits, "with incomplete team span tested", partial)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable Python assertions")
    constants()
    guard_games()
    characters()
    tables()
    matrices()
