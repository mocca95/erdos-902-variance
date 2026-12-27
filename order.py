"""Finite checks for the binary order and interval arguments."""
from itertools import combinations, product
from random import Random


def span(generators):
    result = {0}
    for v in generators:
        result.update([x ^ v for x in result])
    return result


def affine_spaces(m):
    # Enumerate binary subspaces via the unique reduced row echelon basis.
    for h in range(m+1):
        for pivots in combinations(range(m), h):
            free = [(i, j) for i, p in enumerate(pivots)
                    for j in range(p+1, m) if j not in pivots]
            for bits in range(1 << len(free)):
                rows = [1 << p for p in pivots]
                for k, (i, j) in enumerate(free):
                    if bits >> k & 1:
                        rows[i] |= 1 << j
                base = span(rows)
                for offset in range(1 << m):
                    if not any(offset >> p & 1 for p in pivots):
                        yield h, {x ^ offset for x in base}


def short_lists():
    checked = 0
    tight = 0
    for m in range(1, 7):
        full = (1 << m)-1
        for h, space in affine_spaces(m):
            # For each x, deleting any set leaves some projection exactly
            # when all coordinates of one discrepancy are missing.
            def blocked(J):
                return all(J >> x & 1 or all((w ^ ((1 << x)-1)) & J for w in space)
                           for x in range(m))
            J = full
            for i in range(m):
                if blocked(J ^ (1 << i)):
                    J ^= 1 << i
            assert blocked(J)
            assert all(not blocked(J ^ (1 << i)) for i in range(m) if J >> i & 1)
            assert J.bit_count() <= 2*h+3
            if 0 in space:
                assert J.bit_count() <= 2*h+1
                tight += J.bit_count() == 2*h+1
            checked += 1
    print("affine spaces checked", checked, "tight linear lists", tight)


def short_sums():
    rng = Random(902)
    cases = 0
    for d in range(1, 10):
        for _ in range(60):
            E = set(rng.sample(range(1 << d), rng.randrange(1, min(18, 1 << d)+1)))
            domain = sorted(span(E))
            r = len(domain).bit_length()-1
            k = rng.randint(1, 4)
            sums = {0}
            for _ in range(k):
                sums = {x ^ y for x in sums for y in E}
            requests = rng.choices(domain, k=rng.randint(1, 4))
            selected = []
            for v in requests:
                previous = span(selected)
                for size in range(len(E)+1):
                    for exp in combinations(sorted(E), size):
                        z = v
                        for term in exp:
                            z ^= term
                        if z in previous:
                            break
                    else:
                        continue
                    break
                after = span(selected + list(exp))
                assert v in after and len(after) == len(previous) << size
                # Check the sharper local binomial bound in the quotient.
                base = {min(x ^ u for u in previous) for x in sums}
                fibres = {}
                for x in base:
                    image = min(x ^ u for u in after)
                    fibres[image] = fibres.get(image, 0) + 1
                from math import comb
                assert max(fibres.values()) <= sum(comb(size, j) for j in range(2*k+1))
                selected += exp
            assert (1 << len(selected))*len(sums) <= (1 << r)*(r+1)**(2*k*len(requests))
            cases += 1
    print("joint span and fibre checks", cases)


def tournaments():
    total = 0
    nonempty = 0
    for m in range(2, 6):
        keys = list(combinations(range(m), 2)) + [(i, i) for i in range(m)]
        for code in range(1 << len(keys)):
            cols = [0]*m
            for k, (i, j) in enumerate(keys):
                if code >> k & 1:
                    cols[i] |= 1 << j
                    cols[j] |= 1 << i
            cut = m//2
            left, right = list(range(cut)), list(range(cut, m))
            # The column labels here are the actual columns in the ambient
            # binary space of dimension m. The final bit records the order.
            ext = [[cols[i] for i in right], [cols[i] | (1 << m) for i in left]]
            W = span(ext[0]) & span(ext[1])
            checks = []
            for word in range(1 << m):
                val = 0
                for y, v in enumerate(cols):
                    if word >> y & 1:
                        val ^= v
                if val in W:
                    checks.append((word, val))

            def witnesses(J, x):
                return [(w, v) for w, v in checks
                        if not w & ~J and (w & ((1 << x)-1)).bit_count() % 2]

            J = (1 << m)-1
            for i in range(m):
                trial = J ^ (1 << i)
                if all(trial >> x & 1 or witnesses(trial, x) for x in range(m)):
                    J = trial
            for x in range(m):
                if J >> x & 1:
                    continue
                chosen = [y for y in range(m) if J >> y & 1]
                if not all(((cols[y] >> x) & 1) == int(y < x) for y in chosen):
                    continue
                nonempty += 1
                _, val = witnesses(J, x)[0]
                assert (val >> x) & 1
                assert any(((v >> x) & 1) ^ (v >> m) for v in ext[int(x >= cut)])
            total += 1
    print("ordered symmetric matrices", total, "witnesses requiring external tests", nonempty)


if __name__ == "__main__":
    short_lists()
    short_sums()
    tournaments()
