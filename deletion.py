"""Exact small cases and separate decimal diagnostics for deletion.md, critical.md
and shells.md. None of these experiments is used in their asymptotic proofs."""
from decimal import Decimal as D, localcontext
from fractions import Fraction as R
from itertools import combinations
from math import comb
from certify import require


def counts(m, n):
    pairs = list(combinations(range(m), 2))
    ts = [sum(1 << i for i in T) for T in combinations(range(m), n)]
    empty = private = total_s = critical = all_private = 0
    for code in range(1 << len(pairs)):
        wins = [0]*m
        for bit, (i, j) in enumerate(pairs):
            if (code >> bit) & 1:
                wins[i] |= 1 << j
            else:
                wins[j] |= 1 << i
        covered = True
        owners = set()
        for T in ts:
            choices = [i for i, mask in enumerate(wins) if T & mask == T]
            if not choices:
                empty += 1
                covered = False
            if len(choices) == 1:
                private += 1
                owners.add(choices[0])
        total_s += covered
        all_private += len(owners) == m
        critical += covered and len(owners) == m
    size = 1 << len(pairs)
    p = R(1,2**n)
    mu = comb(m-1,n)*p*(1-p)**(m-1-n)
    require(R(private,m*size) == mu)
    require(R(empty,size) == comb(m,n)*(1-p)**(m-n) == mu*m*(1-p)/((m-n)*p))
    print("M n arrays S_n all-private critical",m,n,size,total_s,all_private,critical)


def pivots():
    # One marked player, four unmarked players, all ordered bits off a pivot pair.
    pairs = list(combinations(range(4),2))
    tests = [2**i+2**j for i,j in pairs]
    checked = jumps = 0
    for i, j in pairs:
        free = [(x,y) for x in range(4) for y in range(4) if x!=y and {x,y}!={i,j}]
        for state in range(1 << len(free)):
            rows = [0]*4
            for b,(x,y) in enumerate(free):
                if (state >> b) & 1:
                    rows[x] |= 1 << y
            for marked in range(16):
                eligible = [T for T in tests if T & marked == T]
                def void(x,y):
                    a = list(rows)
                    a[i] |= x << j
                    a[j] |= y << i
                    return int(all(any(T & W == T for W in a) for T in eligible))
                v00,v01,v10,v11 = void(0,0),void(0,1),void(1,0),void(1,1)
                require(v00*v11 == v01*v10)
                gain = v00 + v11 - v01 - v10
                require(gain in (0,1))
                if gain:
                    jumps += 1
                    for a,b in ((i,j),(j,i)):
                        require(any((T>>b)&1 and not (T>>a)&1 and
                                    T & (rows[a] | (1<<b)) == T and
                                    all(T & W != T for W in rows) for T in eligible))
                checked += 1
    print("Pair replacements and positive jumps",checked,jumps)


def crossing(n):
    # Decimal comparison only. mu can be enormous, so compare logarithms.
    with localcontext() as ctx:
        ctx.prec = 100
        p = D(2)**(-n)
        L = D(2).ln()
        low, high = int(L*n*n/p/2),int(2*L*n*n/p)
        def delta(m):
            log_mu = D(comb(m-1,n)).ln() - n*L + (m-n-1)*(1-p).ln()
            return log_mu - D(m).ln().ln()
        while low+1 < high:
            a = (low+high)//2
            if delta(a)>0:
                low=a
            else:
                high=a
        require(delta(low)>0 and delta(high)<=0)
        first = L*n*n + n*D(n).ln() + (1+L.ln()-L)*n
        print("n crossing M and residual", n, high, round(high*p-first,6))


def overlap():
    # Two independent uniform injections into a block of d points.
    for n in range(2,10):
        d = 3*n*n
        denominator = comb(d,n)
        for t in range(n+1):
            prob = R(comb(n,t)*comb(d-n,n-t),denominator)
            require(prob <= R(n*n,d)**t)
            require(R(2**t-1,2**n) <= R(t,n))
    print("Block overlap and exponential comparisons",sum(n+1 for n in range(2,10)))


if __name__ == "__main__":
    for m,n in [(3,1),(4,2),(5,2),(6,2),(6,3)]:
        counts(m,n)
    pivots()
    overlap()
    for n in (8,16,32,64,128):
        crossing(n)
