"""Finite checks for last.md and protected.md. No third-party packages."""
from decimal import Decimal as Dec, localcontext, ROUND_CEILING
from fractions import Fraction as F
from itertools import combinations
from math import comb, isqrt


def boundary(n, k, M):
    def passes(m):
        return M*comb(m-k,n) >= k*comb(m,n)
    low, high = n+k-1, n+k
    while not passes(high):
        high *= 2
    while high > low+1:
        mid = (low+high)//2
        if passes(mid):
            high = mid
        else:
            low = mid
    assert passes(high) and (low < n+k or not passes(low))
    return high


def brackets(n):
    ln_low = sum(F(2, (2*i+1)*3**(2*i+1)) for i in range(24))
    ln_hi = ln_low + F(2*9, 8*49*3**49)
    scale = 10**22
    a = isqrt(isqrt(scale**4//n))
    assert n*a**4 <= scale**4 < n*(a+1)**4
    xlo = (ln_low + F(a,scale))*n*n*(1 << n)
    xhi = (ln_hi + F(a+1,scale))*n*n*(1 << n)
    return tuple(-(-v.numerator//v.denominator) for v in (xlo,xhi))


def thresholds():
    # A numerical estimate supplies a candidate and integer intervals certify it.
    print('n k m0, certified between rational bounds on the size factor')
    with localcontext() as ctx:
        ctx.prec = 90
        for n in (100, 500, 2000, 5000):
            L = Dec(2).ln()
            size = (L+1/Dec(n).sqrt().sqrt())*n*n*(1 << n)
            M = int(size.to_integral_value(rounding=ROUND_CEILING))
            lo,hi = brackets(n)
            for k in (n//10,n//4,3*n//10,n//2,n,2*n):
                m = boundary(n,k,M)
                assert lo*comb(m-k,n) >= k*comb(m,n)
                assert m == n+k or hi*comb(m-k-1,n) < k*comb(m-1,n)
                if k <= n//4:
                    assert m == n+k
                print(n,k,m)


def extensions():
    # One more row. For each B there are k+1 labels, one per subset A of B
    # formed by deleting a single point. Deletion on these labels is injective.
    total = 0
    for n,k in [(4,1),(4,2),(5,3),(7,4)]:
        R = set(range(n+k+1))
        assigned = {}
        for a in combinations(sorted(R),k):
            A = set(a)
            b = tuple(sorted(A | {min(R-A)}))
            j = sorted(b).index(next(iter(set(b)-A)))
            assert (b,j) not in assigned
            assigned[b,j] = a
            assert set(b)-{b[j]} == A
        # The candidate pool for a fixed B is indexed by (B,0),...,(B,k).
        # Changing a label can only increase the set of n-sets it beats.
        for b in combinations(sorted(R),k+1):
            U = R-set(b)
            for j in range(k+1):
                assert set(assigned.get((b,j),b)).isdisjoint(U)
                total += 1
    print('Individual labels checked in the extension construction', total)


def conditional():
    # Exhaust every orientation on five vertices. Check the conditional
    # intersection argument behind (2) with the actual largest conditional
    # probability as a bound, in place of its asymptotic estimate 2p.
    V = range(5)
    games = list(combinations(V,2))
    universe = (1 << (1 << len(games))) - 1
    def win(x, targets):
        bits = {games.index(tuple(sorted((x,y)))):int(x<y) for y in targets}
        outcomes = sum(1 << z for z in range(1<<len(games))
                       if all((z >> i) & 1 == b for i,b in bits.items()))
        return outcomes, set(bits)
    events = [win(i, ((i+1)%5,(i+2)%5)) for i in V]
    events += [win(i, ((i-1)%5,(i+1)%5)) for i in V]
    # Include the reversed directions of games and cyclic overlaps.
    N = len(events)
    avoid = [universe]
    for event,_ in events:
        avoid += [s & ~event for s in avoid]
    assert all(avoid)
    worst = F(0)
    for i,(event,_) in enumerate(events):
        for mask,s in enumerate(avoid):
            if not (mask >> i) & 1:
                worst = max(worst, F((s & event).bit_count(),s.bit_count()))
    assert worst < 1
    count, informative = 0, 0
    for i,(event,variables) in enumerate(events):
        prob = F(event.bit_count(),universe.bit_count())
        for mask,s in enumerate(avoid):
            if (mask >> i) & 1:
                continue
            others = [j for j in range(N) if (mask >> j) & 1]
            near = [j for j in others if events[j][1] & variables]
            far = set(others)-set(near)
            penalty = F(0)
            for j in near:
                involved = variables | events[j][1]
                extra = sum(bool(involved & events[h][1]) for h in far)
                penalty += F((event & events[j][0]).bit_count(),event.bit_count())/(1-worst)**extra
            actual = F((s & event).bit_count(),s.bit_count())
            assert actual >= prob*(1-penalty)
            count += 1
            informative += 0 < penalty < 1
    print('Conditional tests, nontrivial positive corrections, max conditional probability',
          count,informative,worst)


def paley():
    # Independent prefix experiment, every (n-1)-set, with labels starting at 0.
    for q,n in [(19,3),(23,3),(67,4)]:
        D=[sum(1<<x for x in range(q) if pow((y-x)%q,(q-1)//2,q)==1) for y in range(q)]
        arcs={}
        total = empty = 0
        for P in combinations(range(q),n-1):
            U=(1<<q)-1
            for y in P:
                U &= D[y]
            private = 0
            for y in range(q):
                if y in P:
                    continue
                R=U & D[y]
                assert R
                if R.bit_count() == 1:
                    private += 1
                    edge=(R.bit_length()-1,y)
                    arcs[edge]=arcs.get(edge,0)+1
            total += 1
            empty += private == 0
            if (q,P)==(67,(0,1,2)):
                assert [z for z in range(q) if (U >> z) & 1]==[13,32,43,44,45,46,52,53]
                assert not private
        assert set(arcs)=={(x,y) for y in range(q) for x in range(q) if (D[y]>>x)&1}
        assert len(set(arcs.values()))==1
        print('Paley order, private sets per arc, prefixes without private completion, total prefixes',
              q,min(arcs.values()),empty,total)


if __name__ == '__main__':
    extensions()
    conditional()
    paley()
    thresholds()
