"""Finite tests of the local saving and position count in antidiagonal.md."""
from itertools import product


# As a second check, specialize to lambda=mu=1 and the bilinear
# rank-three comparison obtained after the necessary conditions.
# Here the high-rank coefficients and constants vary freely.
def equations(v1, v2, v3, alpha, beta, gamma, delta, c1, c2, c3, d1, d2, reverse):
    theta = d1 ^ reverse
    words = list(product((0, 1), repeat=3))
    # For each of the three separate teams, keep all feasible prefixes.
    rows = [set() for _ in range(3)]
    for x, y, z in words:
        if x == v1:
            rows[0].add((x, y, z))
        if y ^ alpha*x == v2:
            rows[1].add((x, y, z))
        if z ^ beta*y ^ gamma*x ^ delta*x*y == v3:
            rows[2].add((x, y, z))
    paired = []
    for a, b, c in words:
        r1 = [(x,y,z) for x,y,z in rows[0] if x == a ^ c1]
        r2 = [(x,y,z) for x,y,z in rows[1] if y ^ a*x == b ^ c2]
        r3 = [(x,y,z) for x,y,z in rows[2]
              if z ^ a*y ^ ((b ^ theta*a)*x) == c ^ c3]
        if sum(map(bool, (r1, r2, r3))) <= 1:
            return 1
        if not r1:
            paired.append((r2,r3))
    for r2, r3 in paired:
        for a,b in product((0,1), repeat=2):
            if (not any(x == a ^ d1 for x,y,z in r2) and
                    not any(y ^ a*x == b ^ d2 for x,y,z in r3)):
                return 2
    return 0


def positions(m, shift):
    order = [sorted((j for j in range(m) if j != i),
                    key=lambda j: (i+j+shift-1)%m) for i in range(m)]
    def equal(i, j, rank):
        assert i != j
        assert order[i][rank-1] == j and order[j][rank-1] == i

    count, valid = 0, 0
    for k in range(m):
        t = (-2*k-shift-1)%m+1
        if not 10 <= t <= m-10:
            continue
        ii = [(r-k-shift)%m for r in range(4)]
        ell = (k-1)%m
        for r in (1, 2, 3):
            equal(ii[r], k, r)
        for r in (2, 3):
            equal(ii[r], ell, r-1)
        assert (ii[3]-1)%m == ii[2] and (2-ii[3]-shift)%m == ell
        count += 1
        cur = 0
        for b in range(5, m-2):
            if not (2*b < t or 2*b > m+t):
                continue
            j = (k+b)%m
            q = b if 2*b < t else b-1
            for r in range(4):
                equal(j, ii[r], q+r)
            cur += 1
        assert cur >= m/2-9
        valid += cur
    return count, valid


def reduced_checks():
    for flip in (1,0):
        bins = [0]*3
        for data in product((0,1), repeat=12):
            bins[equations(*data, flip)] += 1
        print('theta xor d1',flip,'no saving, w, w+h',*bins)
        if flip:
            assert bins[0] == 0
    totals = [0, 0]
    for m in range(21, 65):
        for shift in range(m):
            values = positions(m,shift)
            totals = [a+b for a,b in zip(totals,values)]
    print('All shifts, m=21..64, regular indices and blocks', *totals)


def local_tables():
    # Normalized rank-three functions. For each of the 512 choices with
    # zero pure terms, test the necessary conditions obtained with w1=s+1.
    # c1,c2 are absorbed into the indices s,p of the high-rank table.
    # Loss of the two lower ranks already forces alpha=s, lambda=1.
    total = retained = 0
    for bits in product((0,1), repeat=9):
        A, B, D = ((0,)+bits[h:h+3] for h in (0,3,6))
        for mu, d1, beta0, gamma0, rho, delta in product((0,1), repeat=6):
            total += 1
            keep = True
            for s,p,w2 in product((0,1), repeat=3):
                w1 = s ^ 1
                ix = 2*w1 + w2
                beta, gamma = beta0 ^ s, gamma0 ^ p ^ rho*s
                h1 = p ^ w2 ^ d1 ^ 1
                for h2 in (0,1):
                    # h2 is translated by d2. Try both x1 values on this line.
                    values = set()
                    for x in (0,1):
                        y = mu*h1*x ^ h2
                        values.add((beta ^ A[ix])*y ^ (gamma ^ B[ix])*x ^ (delta ^ D[ix])*x*y)
                    if len(values) < 2:
                        keep = False
                        break
                if not keep:
                    break
            if keep:
                retained += 1
                assert mu == 1 and A == (0,0,1,1) and not any(D)
                assert B[1] == 1 and B[3] == 1-B[2]
                assert beta0 == 0 and not delta
                assert B[2] == rho and gamma0 == (d1 ^ rho)
                # theta != d1 then gives a direct conflict on i2 and i3
                # by using w1=s, w2=p+1 and adjusting w3.
                if B[2] != d1:
                    for s,p in product((0,1), repeat=2):
                        idx = 2*s + (p ^ 1)
                        assert A[idx] == (beta0 ^ s)
                        assert B[idx] == (gamma0 ^ p ^ rho*s)
    print('Rank-three necessary conditions, tested and retained',total,retained)


def direct_search():
    """No necessary-condition reduction. Test all 16 binary parameters.
    Absorb c1,c2 into s,p and hence translate the constants in (2).
    Renaming w3,h2 absorbs v3,c3,d2. A,B,D at 00 are zero.
    The coefficient theta is B at 10 and d1 is its complement.
    """
    pairs = list(product((0, 1), repeat=2))
    def works(table, lam, mu, alpha0, beta0, gamma0, rho, delta):
        A, B, D = table
        d1 = 1 ^ B[2]
        for s, p in pairs:
            alpha, beta, gamma = alpha0 ^ s, beta0 ^ s, gamma0 ^ rho*s ^ p
            for j, (a, b) in enumerate(pairs):
                # If i1 is blocked, one can also try adding an h-target.
                first = a != s
                possible2 = [x for x in (0, 1) if (alpha ^ lam*a)*x == p ^ b]
                if first and not possible2:
                    return True
                if not first and possible2:
                    continue
                def value(x, y):
                    return (beta ^ A[j])*y ^ (gamma ^ B[j])*x ^ (delta ^ D[j])*x*y
                if len({value(x, y) for x, y in pairs}) == 1:
                    return True  # adjust w3 against the constant
                if first:
                    for h1, h2 in pairs:
                        if h1 ^ d1 in possible2:
                            continue
                        if value(0,h2) == value(1, h2 ^ mu*h1):
                            return True
        return False

    count = 0
    for bits in product((0, 1), repeat=16):
        table = [(0,) + bits[i:i+3] for i in (0,3,6)]
        assert works(table, *bits[9:])
        count += 1
    print('Direct local search, all parameters', count)


def packing():
    for mask in range(1 << 9):
        usable = [i for i in range(9) if mask & (1 << i)]
        if len(usable) > 4:
            assert any(abs(i-j) in (4,5) for i in usable for j in usable)
    for dist in (4,5):
        assert dist+3 in (7,8)
        assert not set(range(4)).intersection(range(dist,dist+4))
    print('Subsets of a nine-point interval', 1 << 9)


if __name__ == '__main__':
    direct_search()
    packing()
    local_tables()
    reduced_checks()
