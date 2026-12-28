"""Exact coefficient checks and enumerated probability tests for affinity.md."""
from collections import defaultdict
from decimal import Decimal as D, localcontext
from fractions import Fraction as Q
from itertools import permutations, product
from math import isqrt, prod

if not __debug__:
    raise RuntimeError("Run without -O")


def root_upper(x):
    """Strict rational upper bound on a nonnegative square root."""
    scale = 10**12
    bound = Q(isqrt(int(x * scale**2)) + 1, scale)
    assert (bound - Q(1, scale))**2 <= x < bound**2
    return bound


V, RATE = Q("1.372"), Q(".12499")
R = Q(1, 198)


def constants():
    b6, b7, d = Q("49.1985"), Q("98.9048"), Q(".504096")
    p8 = b7 - 2*b6
    assert p8 == Q(".5078") > d > Q(".5")
    assert 198 < 2*b7 + Q(".5") < 2*b7 + d < 199
    # r <= R, 1-2q <= g*r <= gap, |delta| <= z, w >= w0.
    g, gap, z = Q(".505"), Q(".0026"), Q(".5013")
    assert d < g and g*R < gap and (1+gap)/2 == z
    w0 = (1-gap**2)/4
    u, h = Q(".118"), Q(".0035")
    assert 2*V*R < u*u and 2*V*R*z*z < h < 1

    # Sparse deficit. The tangent to (1+g*r)^(-2) is 1-2*g*r.
    assert 2*g == Q("1.01") and 2*g*R < 1
    sparse = 2/(1+root_upper(Q(2)))**2
    assert sparse > Q(".34314")
    assert Q(".5") - 2*g*(sparse + R/2) > Q(".15")
    # Inner and outer square roots exceed 1-a*x and 1-b*x for 0 <= x <= h.
    a, b = Q(".501"), Q(".126")
    assert a*h < 1 and 2*a-a*a*h >= 1
    assert b*h < 1 and 2*b-b*b*h >= a/2
    # The rationalized denominator divided by 4 is >= 1-(a+b)*x/2.
    slope = (a+b)/2
    assert slope <= Q(".32")*(1-slope*h)
    assert V/4 < Q(".34314") and V/4*Q(".32")*2*V*z*z < Q(".15")

    # Posterior error, conditional bias, and the two disagreement bounds.
    assert 1-2*V*R/4-u*gap > 0
    assert 2*V*(z*z-w0) + u*g < Q(".065")
    rho = Q(".065")/(1-h)
    assert 2*rho + rho*rho*R < Q(".2")
    y = 1-a*h  # lower bound on sqrt(1-x^2) in (2)
    assert 1/(y*(1+y)) < Q(".503") and g/y < Q(".507")
    bias = Q(".502")
    assert 1/(1+y) < bias and bias/2 == Q(".251")
    assert 2*w0**2 > RATE
    linear = Q(".2") + 2*V*(Q(".503")/2 + 2*bias*root_upper(1+Q(".2")*R))
    radical = V*Q(".507")*root_upper(R) + bias/2 * V*root_upper(2*V)
    assert linear < Q("3.7") and radical < Q(".63")
    assert 4*Q("3.2") == Q("12.8")
    assert Q("3.7") + Q(".63")*Q("3.2") < 6
    assert Q(".63")/Q("12.8") < Q(".05") and 4*RATE < Q(".5")
    print("Rational channel and posterior bounds passed for 0 <= r <= 1/198")

    # The curvature saving decreases with r, the counting correction increases.
    intercept, saving = d-Q(".5"), Q(".12")
    assert intercept == Q(".004096")
    assert (4/(1+d*R)**2 - 1)/24 - intercept/(2-R) > saving
    c = Q(".05") + d*d/4
    for depths, p, r0, base, loss in (
        ("8", p8, Q(1, 199), Q(".00380"), Q(".043")),
        (">= 9", d, Q(0), Q(".00413"), Q(".046")),
    ):
        assert p >= d and p/2-d/4 > 0
        a = RATE*V-p/2+d/4
        assert 0 < 2*a < Q(".1") < 1
        assert 2*a*a > base and 4*a*c + 12*a*a < loss < saving
        margin = base - intercept + (saving-loss)*r0
        assert margin > 0
        print("Depth", depths, "lower minus upper bound on XB >", margin)
    assert (b7+d)/128 == Q(".776632")
    print("Limiting coefficient", (b7+d)/128, "= 0.776632")


TOL = D("1e-58")


def close(x, y):
    assert abs(x-y) < TOL, (x, y)


def dot(a, b):
    return sum(x*y for x, y in zip(a, b))


def hybrid_affinities(atoms, signs, q, r, u):
    """Enumerate all outcomes after each sparse-to-sign replacement."""
    s = r/(1-q)
    # Log likelihood ratio of a disjoint component at the query size.
    m, k = len(atoms[0]), sum(atoms[0])
    n = m*r

    def F(x):
        return x*x.ln() - (x-1)*(x-1).ln()

    close(n*(s/r).ln() + (m-k-n)*(1-s).ln() - (m-n)*(1-r).ln(),
          n*(F(m/n)-F((m-k)/n)))
    for cut in range(len(signs[0])+1):
        affinity = D(0)
        for z in signs:
            reference = D(2)**(-cut) * prod(r if t == 1 else 1-r for t in z[cut:])
            mixture = D(0)
            for row in atoms:
                signal = prod((1+u*t*(p-q))/2 for t, p in zip(z[:cut], row))
                sparse = prod(s*(1-p) if t == 1 else 1-s*(1-p)
                              for t, p in zip(z[cut:], row[cut:]))
                mixture += signal*sparse/len(atoms)
            affinity += (mixture*reference).sqrt()
        yield affinity


def posterior(atoms, signs, q, u, n):
    """Differentiate the product likelihood directly, including the limit at zero."""
    post, roots = {}, {}
    first = second = D(0)
    for z in signs:
        weights = []
        du = duu = D(0)
        for row in atoms:
            weight, slope, curvature = D(1), D(0), D(0)
            for sign, p in zip(z, row):
                b = sign*(p-q)
                factor = 1+u*b
                curvature = curvature*factor + 2*slope*b
                slope = slope*factor + weight*b
                weight *= factor
            weights.append(weight)
            du += slope/len(atoms)
            duu += curvature/len(atoms)
        total = sum(weights)
        post[z] = [w/total for w in weights]
        root = roots[z] = (total/len(atoms)).sqrt()
        first += du/(2*root)
        second += duu/(2*root) - du**2/(4*root**3)
    mass = sum(roots.values())
    nu = {z: root/mass for z, root in roots.items()}
    if not u:
        close(first, 0)
        close(mass, len(signs))
    direct = -2*(first/u if u else second)/(n*mass)
    return post, nu, mass/len(signs), direct


def tilted_moments(atoms, post, nu, q, u, n, direct):
    """Compute each omitted posterior by averaging out one likelihood factor."""
    h, delta, err = {}, {}, {}
    w = q*(1-q)
    predicted = D(0)
    for z, prob in nu.items():
        h[z] = [dot(post[z], col)-q for col in zip(*atoms)]
        close(sum(h[z]), 0)
        delta[z] = []
        err[z] = [a-u*w*t for a, t in zip(h[z], z)]
        for j, t in enumerate(z):
            flip = z[:j] + (-t,) + z[j+1:]
            # nu squared is proportional to the original likelihood.
            weights = [prob**2*p + nu[flip]**2*f for p, f in zip(post[z], post[flip])]
            d = dot(weights, [row[j] for row in atoms])/sum(weights)-q
            delta[z].append(d)
            x = u*d
            y = (1-x*x).sqrt()
            p = prob/(prob+nu[flip])
            close(t*(2*p-1), x/(1+y))
            plus, minus = p/(1+x*t), (1-p)/(1-x*t)
            close(plus+minus, 1/y)
            close(t*(plus-minus), -x/(y*(1+y)))
            close(plus/(1+x*t) + minus/(1-x*t), (1+x*x-2*(1-y))/y**4)
            close(err[z][j], d*(1-u*u*w+u*t*(1-2*q))/(1+x*t))
            predicted += prob*d*d/(y*(1+y))/n
    S = sum(p*dot(delta[z], delta[z]) for z, p in nu.items())/n
    close(direct, predicted)
    assert predicted + TOL >= S/2
    return h, delta, err, S


def sequential(nu, delta, u, in_range):
    """Build the joint distribution forward, branching at each pair of signs."""
    mass, abs_delta = defaultdict(D), defaultdict(D)
    for z, p in nu.items():
        for j, d in enumerate(delta[z]):
            mass[z[:j]] += p
            abs_delta[z[:j]] += p*abs(d)
        mass[z] += p
    bias = {}
    joint = {((), ()): D(1)}
    for j in range(len(next(iter(nu)))):
        layer = {}
        for (z, t), p in joint.items():
            b = bias[z] = (mass[z+(1,)]-mass[z+(-1,)])/mass[z]
            if in_range:
                assert abs(b)*mass[z] <= D(".502")*u*abs_delta[z] + TOL
            for sign in (-1, 1):
                # Match as much as possible on the diagonal of the 2 by 2 table.
                marginal = mass[z+(sign,)]/mass[z]
                match = min(marginal, D(".5"))
                layer[z+(sign,), t+(sign,)] = p*match
                if marginal > match:
                    layer[z+(sign,), t+(-sign,)] = p*(marginal-match)
        joint = layer
    return joint, bias


def coupling(atoms, post, nu, h, delta, err, S, q, r, v, u, n, in_range):
    """Sum both bounds in (4) and the actual posterior intersection."""
    m, X, w = len(atoms[0]), 1/r, q*(1-q)
    joint, bias = sequential(nu, delta, u, in_range)
    z_mass, t_mass, mismatch = defaultdict(D), defaultdict(D), defaultdict(D)
    conditional_h = {t: [D(0)]*m for t in nu}
    conditional_p = {t: [D(0)]*len(atoms) for t in nu}
    disagree = weighted = cross = norm = D(0)
    for (z, t), p in joint.items():
        z_mass[z] += p
        t_mass[t] += p
        for j in range(m):
            if z[j] != t[j]:
                mismatch[z, j] += p
                disagree += p/n
                weighted += p*abs(err[z][j])/n
            conditional_h[t][j] += p*len(nu)*h[z][j]
        for i, a in enumerate(post[z]):
            conditional_p[t][i] += p*len(nu)*a
        remainder = [a-u*w*b for a, b in zip(h[z], t)]
        cross += p*dot(t, remainder)/n
        norm += p*dot(remainder, remainder)/n

    for z, p in nu.items():
        close(z_mass[z], p)
        close(t_mass[z]*len(nu), 1)
        close(sum(conditional_p[z]), 1)
        for j, sign in enumerate(z):
            b = bias[z[:j]]
            close(mismatch[z, j]/p, max(0, sign*b)/(1+abs(b)))
    for j in range(m):
        close(sum(mismatch[z, j] for z in nu),
              sum(p*abs(bias[z[:j]])/2 for z, p in nu.items()))
    if u:
        assert disagree > 0 and weighted > 0

    # Given T=t, draw independently from the mixtures at t and -t.
    paired = intersection = D(0)
    for t in nu:
        opposite = tuple(-s for s in t)
        paired -= dot(conditional_h[t], conditional_h[opposite])/len(nu)/n
        intersection += sum(a*b*dot(row, other)
                            for a, row in zip(conditional_p[t], atoms)
                            for b, other in zip(conditional_p[opposite], atoms))/len(nu)
    close(paired, (m*q*q-intersection)/n)
    assert intersection + TOL >= min(dot(a, b) for a in atoms for b in atoms)

    ze = sum(p*dot(z, err[z]) for z, p in nu.items())/n
    ee = sum(p*dot(err[z], err[z]) for z, p in nu.items())/n
    first = u*u*w*w*X + 2*u*w*cross - norm
    second = 2*v*w*w + 2*u*w*ze - ee - 8*u*w*weighted - 8*u*u*w*w*disagree
    assert paired + TOL >= first and first + TOL >= second
    if in_range:
        factor = 1+D(".2")*r
        assert ee <= factor*S + TOL
        assert ze + TOL >= -u*(D(".503")*S+D(".507")*r*(X*S).sqrt())
        assert disagree <= D(".251")*u*(X*S).sqrt() + TOL
        assert weighted <= D(".502")*u*factor.sqrt()*S + TOL
        assert second + TOL >= D(".12499")*v-(1+6*r)*S-D(".05")*r
    return sum(p > TOL for p in joint.values())


def decimal(x):
    return D(x.numerator)/x.denominator


def case(strings, ratio, signal):
    atoms = [tuple(map(int, row)) for row in strings]
    m, k = len(atoms[0]), sum(atoms[0])
    assert all(len(row) == m and sum(row) == k for row in atoms)
    assert len(set(atoms)) == len(atoms) and len(set(map(sum, zip(*atoms)))) > 1
    in_range = 0 <= 1-2*Q(k, m) <= Q(".505")*ratio and ratio <= R
    q, r, v = D(k)/m, decimal(ratio), decimal(signal)
    n, u = m*r, (2*v*r).sqrt()
    signs = list(product((-1, 1), repeat=m))
    post, nu, affinity, direct = posterior(atoms, signs, q, u, n)
    hybrids = list(hybrid_affinities(atoms, signs, q, r, u))
    close(hybrids[-1], affinity)
    if in_range:
        assert all(a <= b+TOL for a, b in zip(hybrids, hybrids[1:]))
    h, delta, err, S = tilted_moments(atoms, post, nu, q, u, n, direct)
    pairs = coupling(atoms, post, nu, h, delta, err, S, q, r, v, u, n, in_range)
    return len(signs), pairs


if __name__ == "__main__":
    constants()
    # For q=1/2 use n=m*r as a positive normalization in the probability
    # identities. The unequal-density example has n=1 and tests (2) and (4)
    # outside the range of the uniform numerical bounds.
    with localcontext() as ctx:
        ctx.prec = 78
        # A pairwise intersecting family with no nonidentity coordinate symmetry.
        six = ("100101", "111000", "010110", "100011", "001110", "110100")
        assert all(any(a == b == "1" for a, b in zip(x, y)) for x in six for y in six)
        assert sum(all("".join(row[i] for i in perm) in six for row in six)
                   for perm in permutations(range(6))) == 1
        print("Nonuniform coordinate means at v = 0, 1/3 and 1.372")
        for family, ratio in (
            (("1100", "0110", "1001"), R),
            (("11000", "10100", "01100", "00011"), Q(1, 5)),
            (six, Q(1, 256)),
        ):
            results = [case(family, ratio, v) for v in (Q(0), Q(1, 3), V)]
            print("m =", len(family[0]), "r =", ratio,
                  "sign vectors", sum(a for a, b in results),
                  "joint masses above tolerance", sum(b for a, b in results))
        print("Two derivative calculations and both inequalities in (4) passed")
        print("Decimal precision", ctx.prec, "absolute tolerance", TOL)
