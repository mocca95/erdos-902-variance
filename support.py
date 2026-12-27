"""Direct checks of the certificate condition in support.md (Python 3.10+)."""
from itertools import combinations
from random import Random
from math import comb
from fractions import Fraction
from repair import tournament, profile, bits


def audit_changes(size, n, rounds):
    rng = Random(902)
    cases = unaffected = single = shared = lost = 0
    for _ in range(rounds):
        losses = tournament(size, rng)
        originals = profile(losses, n)
        private = [(test, y) for test, (y, _) in originals.items()
                   if y.bit_count() == 1]
        for vertices in combinations(losses, 4):
            arcs = [(a, b) if losses[b] & a else (b, a)
                    for a, b in combinations(vertices, 2)]
            for mask in range(1, 1 << len(arcs)):
                after = losses.copy()
                support = 0
                for i, (a, b) in enumerate(arcs):
                    if mask & (1 << i):
                        support |= a | b
                        after[b] ^= a
                        after[a] ^= b
                if support != sum(vertices):
                    continue
                cases += 1
                for test, y in private:
                    removed = [x for x in bits(test) if not (after[x] & y)]
                    if not removed:
                        unaffected += 1
                        continue
                    assert support & y
                    candidates = sum(losses)
                    for x in bits(test):
                        candidates &= after[x]
                    if not candidates:
                        lost += 1
                        continue
                    assert not candidates & ~support
                    # Check the condition with every lost arc as distinguished.
                    if (test & support).bit_count() >= 2:
                        shared += 1
                        assert (test & support).bit_count() >= len(removed)
                    else:
                        single += 1
                        assert len(removed) == 1
                        for z in bits(test & ~support):
                            assert candidates & losses[z] == candidates
    assert min(unaffected, single, shared, lost) > 0
    print('order', size, 'n', n, 'rounds', rounds, 'changes', cases)
    print('private incidences by outcome', unaffected, single, shared, lost)


def check_moment():
    # N labels remaining after pinning x. S of size s is inside Q of size q.
    checks = 0
    for N in range(3, 19):
        for k in range(1, N+1):
            for q in range(1, N+1):
                moment = Fraction(sum(4**i*comb(q, i)*comb(N-q, k-i)
                                      for i in range(k+1)), comb(N, k))
                if (1 + Fraction(3*k, N))**q > 2:
                    continue
                assert moment <= 2
                for s in range(1, q+1):
                    for b in range(1, k+1):
                        val = 0
                        for i in range(b, k+1):
                            for j in range(k-i+1):
                                val += (2**(i+j)*comb(s, i)*comb(q-s, j)
                                        * comb(N-q, k-i-j))
                        assert Fraction(val, comb(N,k)) <= 2*Fraction(4*(k+1)*s, N+1)**b
                        checks += 1
    print('restricted moment comparisons', checks)


if __name__ == '__main__':
    check_moment()
    audit_changes(8, 2, 4)
    audit_changes(9, 3, 4)
