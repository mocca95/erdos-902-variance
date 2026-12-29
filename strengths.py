"""Rational bounds and a finite coupling experiment for strengths.md."""
from fractions import Fraction as Q
from itertools import product
from math import prod, sqrt, isclose

if not __debug__:
    raise RuntimeError("Run without -O")


def constants():
    # Weight f(v)=(sqrt(v)-a)_+/N on [0,b^2].
    a, b = Q(".924"), Q("1.17132")
    V, R, g = Q("1.372"), Q(1, 198), Q(".505")
    assert a < b and b*b < V
    N = 2*((b**3-a**3)/3-a*(b*b-a*a)/2)
    M = 2*((b**4-a**4)/4-a*(b**3-a**3)/3)/N
    J = (M-a)/N
    H = (b-a)/N
    assert H > 0 and M > a and J > 1

    # Coupling conditional on T. The earlier bounds are from affinity.py.
    assert 1+Q(".2")*R < Q("1.001")**2
    assert Q(".503")+2*Q(".502")*Q("1.001") < Q("1.51")
    assert R < Q(".072")**2 and 2*V < Q("1.657")**2
    assert Q(".507")*Q(".072")+Q(".502")*Q("1.657")/4 < Q(".25")
    assert Q(".1")+Q("1.004")*2*V/4 < Q(".8")
    assert M*b/4 < Q(".33")
    K = Q("1.6")+Q(".64")*R+Q("1.51")*M*b*H/J+Q(".33")*Q("2.5")
    assert K < Q("5.4") and Q(".33")/10 == Q(".033")
    print("Rational channel bounds passed. Weight moments", float(M), float(J))

    # Upper and lower affine functions of r=1/X and e=d-(X-2Y).
    assert (4/(1+g*R)**2-1)/24-(g-Q(".5"))/(2-R) > Q(".12")
    x, p = Q("98.9048"), Q(".5078")
    assert x-2*Q("49.1985") == p
    for i, d, den in ((8, ".50461", 199), (9, ".50473", 398),
                      (10, ".50461", 795), (11, ".50453", None),
                      (12, ".50453", None)):
        d = Q(d)
        assert Q(".5") < d < g and 2*x+Q(".5") > 198
        x = 2*x + d
        if den is not None:
            assert x < den
        r0 = Q(1, den) if den else Q(0)
        base = (Q(".12499")*M*M-p/2+d/4)/(2*J)
        penalty = Q("5.4")*base+(g*g/4+Q(".033"))/(2*J)
        assert base > 0 and penalty < Q(".12") and 1/(4*J) < 1
        margin = base+Q(".5")+(Q(".12")-penalty)*r0-d
        assert margin > Q(".000004")
        print("Depth", i if i < 12 else ">=12", "margin >", Q(".000004"))
        p = d
    assert (x+p)/2**12 == Q(".776636171875")
    print("Limiting coefficient", float((x+p)/2**12))


def coupling():
    """Enumerate a tilted law and reconstruct its sequential maximal coupling."""
    atoms = [(1, 1, 0, 0), (1, 0, 1, 0), (0, 0, 1, 1)]
    signs = list(product((-1, 1), repeat=4))
    m, q, r = 4, .5, 1/200
    w = q*(1-q)
    distributions = []
    dot = lambda x, y: sum(i*j for i, j in zip(x, y))
    for v in (.87, 1.05, 1.36):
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
    H = {t: [sum(table[t][j] for _, table in distributions)/3 for j in range(m)] for t in signs}
    u = sum(x for x, _ in distributions)/3
    anti, bound = 0, 0
    for t in signs:
        e = [h-u*w*y for h, y in zip(H[t], t)]
        anti -= dot(H[t], H[tuple(-x for x in t)])
        bound += m*(u*w)**2+2*u*w*dot(t, e)-dot(e, e)
    assert anti >= bound-1e-12
    print("Enumerated three tilted laws, their maximal couplings and the mixed overlap.")


if __name__ == "__main__":
    constants()
    coupling()
