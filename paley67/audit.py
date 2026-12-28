"""Independent audit of {forced,exchange}.txt by subset transforms."""
from ast import literal_eval
from collections import Counter
from itertools import combinations
from pathlib import Path
import re

if not __debug__:
    raise RuntimeError("Run without -O")

source = Path(__file__).resolve().parent
forced_log = iter((source/"forced.txt").read_text().splitlines())
exchange_log = iter((source/"exchange.txt").read_text().splitlines())


def inspect(p,n):
    V = set(range(p))
    pred = [{x for x in V if pow(y-x, (p-1)//2, p) == 1} for y in range(p)]
    def common(xs):
        return set.intersection(*(pred[x] for x in xs))
    full = Counter(len(common((0,)+tail)) for tail in combinations(range(1,p),n-1))
    assert next(forced_log)==f"order {p} n {n} anchored full tests {sorted(full.items())}"
    if 0 in full:
        assert next(forced_log)=="Not S_n"
        print(p, "full histogram verified, failures", full[0])
        return
    k = n//2
    R = common(range(k))
    rows = sorted(R)
    r = len(R)
    tests = [common(xs) for xs in combinations(range(p),n-k)]
    assert all(R & t for t in tests)
    a = 1 if k==1 else p-1  # affine group transitive on unordered pairs
    histogram = Counter(len(R&t) for t in tests)
    private = Counter(next(iter(R&t)) for t in tests if len(R&t)==1)
    degrees = Counter(private[x] for x in R)

    # Bit i represents the specific outside set X_i, of size 0,1, or 2.
    X = [set(xs) for b in range(3 if k==2 else 1)
         for xs in combinations(sorted(V-R),b)]
    allX = (1<<len(X))-1
    supplier = {x:sum(1<<j for j,T in enumerate(X) if x in T) for x in V-R}
    allowed = [allX]*(1<<r)
    for t in tests:
        J = sum(1<<i for i,x in enumerate(rows) if x in t)
        ok = 0
        for x in t-R:
            ok |= supplier[x]
        allowed[J] &= ok
    # Delete rows in J. X is feasible iff it covers every test with
    # all of its original R-suppliers in J. Intersect over all subsets.
    bysize = [0]*(r+1)
    for J, ok in enumerate(allowed):
        j = J
        while j and ok:
            bit = j & -j
            ok &= allowed[J^bit]
            j ^= bit
        allowed[J] = ok
        bysize[J.bit_count()] |= ok
    optimum = [None]*len(X)
    assigned = 0
    for b in range(r,-1,-1):
        fresh = bysize[b] & ~assigned
        assigned |= fresh
        while fresh:
            bit = fresh & -fresh
            i = bit.bit_length()-1
            optimum[i] = r-b + len(X[i])
            fresh ^= bit
    assert assigned==allX
    core = [((r,len(private),optimum[0]),a)]
    hist = sorted((i,m*a) for i,m in histogram.items())
    deg = sorted((i,m*a) for i,m in degrees.items())
    assert next(forced_log)==f"prefix size {k} (rows, forced, min retained): {core}"
    assert next(forced_log)==f"intersection histogram {hist}"
    assert next(forced_log)==f"private completions per incident row {deg}"
    print(p, "full and local histograms verified",core)
    if k==1:
        return
    assert next(exchange_log)==f"order {p} initial {r}"
    for b in range(3):
        data = Counter(m for m,T in zip(optimum,X) if len(T)==b)
        line = next(exchange_log)
        prefix,values=line.split(" witness ")
        assert prefix==f"outside {b} distribution {sorted(data.items())} minimum {min(data)}"
        H = set(literal_eval(values))
        assert H<=V and len(H-R)==b and len(H)==min(data)
        assert all(H&t for t in tests)
        print("  outside",b,sorted(data.items()),"witness verified")
        if (p,b)==(67,1):
            print("  15-player witness",sorted(H),"multiplicities",
                  sorted(Counter(len(H&t) for t in tests).items()))


for p,n in [(7,2),(19,3),(67,4),(71,4),(79,4),(83,4),(103,4)]:
    inspect(p,n)
assert list(forced_log)==[] and list(exchange_log)==[]
