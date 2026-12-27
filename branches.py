"""Finite experiment for the 902. The Boolean recurrence uses actual tournament columns.
For a row set R an action requests elimination of a test T in R, |T|<=n.
All its possible answers x satisfy T intersect D(x) empty. A legal test
has at least one such answer. No solver or external data is needed.
"""
from functools import lru_cache
from itertools import combinations
from random import Random


def indices(mask):
    while mask:
        bit = mask & -mask
        yield bit.bit_length() - 1
        mask ^= bit


def tour(m, rng):
    D = [0]*m
    for i,j in combinations(range(m),2):
        if rng.randrange(2):
            D[i] |= 1<<j
        else:
            D[j] |= 1<<i
    return tuple(D)


def solve(D, n):
    m = len(D)
    assert 1 <= n <= m
    full = (1 << m) - 1
    # E[t] contains all x for which t is not retained: x=t or x beats t.
    E = [d | (1 << i) for i,d in enumerate(D)]
    @lru_cache(None)
    def actions(R):
        private, unique, all_choices = set(),set(),set()
        for h in range(min(n,R.bit_count())+1):
            for T in combinations(indices(R),h):
                allowed = full
                for y in T:
                    allowed &= E[y]
                if not allowed:
                    continue
                all_choices.add(allowed)
                if allowed & (allowed-1) == 0:
                    unique.add(allowed)
                    if h == n and all((1<<y) != allowed for y in T):
                        private.add(allowed)
        return private, unique, all_choices

    @lru_cache(None)
    def win(R, k, case):
        if k == 0:
            return not R
        if not R:
            return case != 0
        if case == 0 and R.bit_count() < n*k:
            return False
        if case == 3:
            return any(win(R & col, k-1, case) for col in D)
        return any(all(win(R & D[x],k-1,case) for x in indices(a))
                   for a in actions(R)[case])
    result = tuple(int(win(full,n,case)) for case in range(4))
    assert tuple(sorted(result)) == result
    assert result[3] == any(all(any(not ((D[x] >> y) & 1) for x in targets)
                                     for y in range(m))
                            for targets in combinations(range(m),n))
    return result


def direct(D,n):
    # Independent reference, checking elimination by explicit loops.
    ground = tuple(range(len(D)))
    @lru_cache(None)
    def rec(R,k,case):
        if not R or k == 0:
            return not R and (case != 0 or k == 0)
        good = {x for x in ground if rec(tuple(y for y in R if D[x] & (1<<y)),k-1,case)}
        if case == 3:
            return bool(good)
        if not good:
            return False
        for h in range(min(n,len(R))+1):
            for T in combinations(R,h):
                a = {x for x in ground if all(not (D[x] & (1<<y)) for y in T)}
                if not a or not a<=good:
                    continue
                if case <= 1 and len(a) > 1:
                    continue
                if case == 0 and (h<n or a.intersection(T)):
                    continue
                return True
        return False
    return tuple(int(rec(ground,n,case)) for case in range(4))


def run():
    print('M n count | private unique branching unrestricted | example D for strict gap')
    for m,n,total in ((4,2,64),(5,2,1024),(5,3,1024),(7,3,256),(9,3,256),(11,3,256),(15,3,128),(19,3,64),(23,3,32),(27,3,16)):
        sums = [0]*4
        rng = Random(902000+m)
        example = None
        for j in range(total):
            if m<=5:
                d = [0]*m
                for b,(x,y) in enumerate(combinations(range(m),2)):
                    if j & (1<<b):
                        d[x] |= 1<<y
                    else:
                        d[y] |= 1<<x
                D = tuple(d)
            else:
                D = tour(m,rng)
            vals = solve(D,n)
            if m<=5 or (j<4 and m<=15):
                assert vals == direct(D,n)
            if vals[1]<vals[2] and example is None:
                example = D
                assert vals == direct(D,n)
            sums = [a+b for a,b in zip(sums,vals)]
        print(m,n,total,'|',*sums,'|',example,flush=True)
    for D, expected in (((4,1,2,7),(0,0,1,1)),
                        ((38,84,104,19,69,26,41),(0,0,0,1)),
                        ((28,197,200,162,78,87,9,113),(0,0,0,1))):
        assert all(not (d >> x) & 1 and 0 <= d < 1<<len(D) for x,d in enumerate(D))
        assert all(((D[i]>>j) ^ (D[j]>>i)) & 1 for i,j in combinations(range(len(D)),2))
        assert solve(D,2) == direct(D,2) == expected
        pairs = [(x,y) for x,y in combinations(range(len(D)),2) if not D[x]&D[y]]
        print('D =',D,'n = 2',expected,'dominating pairs',pairs)


if __name__ == '__main__':
    run()
