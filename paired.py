"""Rational comparisons and a finite coupling experiment for paired.md."""
from fractions import Fraction as Q
from itertools import product
from math import isclose, isqrt, prod, sqrt

if not __debug__:
    raise RuntimeError("Run without -O")


def root(x):
    """Enclose the square root between rational endpoints."""
    den = 10**12
    z = Q(isqrt(int(den**2*x)), den)
    w = z+Q(1, den)
    assert z*z <= x < w*w
    return z, w


def constants():
    V, R, g = Q("1.372"), Q(1, 198), Q(".505")
    assert 1+Q(".2")*R < Q("1.001")**2
    assert Q(".503")+2*Q(".502")*Q("1.001") < Q("1.51")
    assert R < Q(".072")**2 and 2*V < Q("1.657")**2
    assert Q(".507")*Q(".072")+Q(".502")*Q("1.657")/4 < Q(".25")
    assert Q(".1")+Q("1.004")*2*V/4 < Q(".8")
    assert Q("1.6")+Q(".64")*R < Q("1.61")
    assert Q("1.25")*(Q("1.51")+Q(".25")*Q("2.5")) < Q("2.67")
    assert Q("1.25")*Q(".025")+g*g/4 < Q(".096")
    assert (4/(1+g*R)**2-1)/24-(g-Q(".5"))/(2-R) > Q(".12")
    print("Rational channel bounds passed.")


def recurrence():
    points = [(1241,1241), (1284,1188), (1317,1125), (1342,1054),
              (1358,974), (1367,888), (1372,796)]
    points = [(Q(x,1000), Q(y,1000)) for x,y in points]
    assert points[0][0] == points[0][1] and points[-1][0] <= Q("1.372")
    assert all(x+y <= Q("2.5") and y > 0 for x,y in points)
    x, p = Q("98.9048"), Q(".5078")
    assert x-2*Q("49.1985") == p
    for i, d, den in ((8, ".50493", 199), (9, ".50499", 398),
                      (10, ".50488", None), (11, ".50488", None)):
        d = Q(d)
        assert Q(".5") < d < Q(".505") and 2*x+Q(".5") > 198
        x = 2*x + d
        if den is not None:
            assert x < den
        r0 = Q(1, den) if den else Q(0)
        base = penalty = coefficient = 0
        for (v,w), (vv,ww) in zip(points,points[1:]):
            a,b = vv-v,w-ww
            assert b >= a > 0
            c0,c1 = root(a*b)
            k1 = Q("1.61")+Q("2.67")*root(b/a)[1]
            h = [Q(".12499")*(root(v*w)[j]+root(vv*ww)[j])/2-p/2+d/4
                 for j in (0,1)]
            assert h[0] > 0
            base += c0*h[0]
            penalty += c1*(k1*h[1]+Q(".096"))
            coefficient += c1/2
        margin = base+Q(".5")+(Q(".12")-penalty)*r0-d
        assert penalty < Q(".12") and coefficient < 1 and margin > Q(".000005")
        print("Depth", i if i < 11 else ">=11", "margin >", Q(".000005"))
        p = d
    assert (x+p)/2**11 == Q(".77663853515625")
    print("Limiting coefficient", float((x+p)/2**11))


def coupling():
    """Enumerate a tilted law and reconstruct its sequential maximal coupling."""
    atoms = [(1, 1, 0, 0), (1, 0, 1, 0), (0, 0, 1, 1)]
    signs = list(product((-1, 1), repeat=4))
    m, q, r = 4, .5, 1/200
    w = q*(1-q)
    distributions = []
    dot = lambda x, y: sum(i*j for i, j in zip(x, y))
    for v in (.796, 1.241, 1.372):
        u = sqrt(2*v*r)
        post, law, S = {}, {}, 0
        for z in signs:
            weights = [prod(1+u*t*(x-q) for x, t in zip(p, z)) for p in atoms]
            law[z] = sqrt(sum(weights)/len(atoms))
            post[z] = [dot(weights, [p[j]-q for p in atoms])/sum(weights) for j in range(m)]
        total = sum(law.values())
        law = {z: mass/total for z, mass in law.items()}
        for z in signs:
            for j in range(m):
                rest = [prod(1+u*z[k]*(p[k]-q) for k in range(m) if k != j) for p in atoms]
                delta = dot(rest, [p[j]-q for p in atoms])/sum(rest)
                S += law[z]*delta*delta
        joint = {}
        for z, t in product(signs, repeat=2):
            c = 1
            for j in range(m):
                mass = sum(a for x, a in law.items() if x[:j] == z[:j])
                prob = sum(a for x, a in law.items() if x[:j+1] == z[:j+1])/mass
                c *= min(.5, prob) if z[j] == t[j] else max(0, prob-.5)
            joint[z, t] = c
        assert all(isclose(sum(joint[z, t] for t in signs), law[z]) for z in signs)
        assert all(isclose(sum(joint[z, t] for z in signs), 1/len(signs)) for t in signs)
        H = {}
        shift, remainder, direction = 0, 0, 0
        for t in signs:
            avg = lambda values: len(signs)*dot([joint[z, t] for z in signs], values)
            H[t] = [avg([post[z][j] for z in signs]) for j in range(m)]
            shift += sum(avg([z[j]-t[j] for z in signs])**2 for j in range(m))/len(signs)
            e = [h-u*w*y for h, y in zip(H[t], t)]
            remainder += dot(e, e)/len(signs)
            direction += dot(e, t)/len(signs)
        assert shift <= (1.004*u)**2*S
        assert remainder <= (1+.8*r)**2*S
        # The proof normalizes by n=m*r.
        assert direction >= -u*(1.51*S+.25*sqrt(m*r*S))
        distributions.append((u, H))
    for v, H in distributions:
        for z, K in distributions:
            anti, bound = 0, 0
            c, d = v*w, z*w
            for t in signs:
                other = K[tuple(-x for x in t)]
                e = [h-c*y for h, y in zip(H[t], t)]
                g = [h+d*y for h, y in zip(other, t)]
                anti -= dot(H[t], other)
                bound += m*c*d+d*dot(t, e)-c*dot(t, g)-sqrt(dot(e, e)*dot(g, g))
            assert anti >= bound-1e-12
    print("Enumerated three tilted laws, their maximal couplings and nine paired overlaps.")


if __name__ == "__main__":
    constants()
    recurrence()
    coupling()
