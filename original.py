"""Small independent checks for original.md. Uses only the standard library."""
from collections import Counter
from fractions import Fraction
from itertools import product, permutations
from math import comb, factorial, prod

from coherent import kernel, GRID, CUT

if not __debug__:
    raise RuntimeError("Run without -O")


def row_check(m, r, h):
    """Sum the character on all m by r bit arrays, separately at each count."""
    tests = Counter()
    characters = Counter()
    good = 2**r - 1
    for rows in product(range(good + 1), repeat=m):
        j = rows.count(good)
        tests[j] += 1
        characters[j] += (-1)**sum(r - bin(row).count("1") for row in rows[:h])
    for j in range(m + 1):
        assert tests[j] == comb(m, j) * good**(m-j)
        predicted = sum(comb(h, i) * comb(m-h, j-i) * (-1)**(h-i)
                        * good**((m-h)-(j-i))
                        for i in range(h+1) if 0 <= j-i <= m-h)
        assert predicted == characters[j]
    return sum(tests.values()), [characters[j] for j in range(m + 1)]


def change_check(r, weights, denominator):
    """Direct transition sums for every initial row, keeping both fair bits."""
    assert len(weights) == r and sum(weights) <= denominator
    no_change = denominator - sum(weights)
    size = 1 << r
    signs = [(-1)**(r - bin(i).count("1")) for i in range(size)]
    transition = [[0] * size for _ in range(size)]
    for i in range(size):
        transition[i][i] += 2*no_change
        for j, weight in enumerate(weights):
            transition[i][i | (1 << j)] += weight
            transition[i][i & ~(1 << j)] += weight
    for i in range(size):
        assert sum(transition[i]) == 2*denominator
        assert all(transition[i][j] == transition[j][i] for j in range(size))
        assert sum(a*b for a, b in zip(transition[i], signs)) == 2*no_change*signs[i]
    return size


def discrete_integral(k):
    """Discrete analogue with two coordinates, testing the first surviving degree."""
    h = 2*k
    measure = kernel((k, k))
    for j in range(h+1):
        value = sum(weight * (GRID-sum(z))**j for z, weight in measure.items())
        if j < h:
            assert value == 0
    base = sum(comb(i+k-1, k-1) * comb(j+k-1, k-1)
               for i in range(CUT[1]+1) for j in range(CUT[1]+1)
               if i+j <= CUT[2])
    assert value == factorial(h)*base > 0
    return Fraction(value, GRID**h)


def products(n, r, negatives):
    """Exact mean on ordered distinct r-tuples, computed by counting subsets."""
    return Fraction(sum((-1)**j * comb(negatives, j)*comb(n-negatives, r-j)
                        for j in range(r+1)), comb(n, r))


def enumerate_products(n, r):
    for negatives in range(n+1):
        signs = [-1]*negatives + [1]*(n-negatives)
        observed = sum(prod(t) for t in permutations(signs, r))
        assert observed == products(n, r, negatives)*comb(n, r)*factorial(r)


if __name__ == "__main__":
    for case in [(6, 2, 4), (5, 3, 3), (4, 4, 4), (8, 2, 4)]:
        total, by_count = row_check(*case)
        print("Rows, columns, selected rows", case, "arrays", total,
              "signed sums by successful row count", by_count)
    transitions = sum(change_check(r, weights, 16)
                      for r in range(1, 6)
                      for weights in product(range(5), repeat=r) if sum(weights) <= 4)
    print("Initial row and change parameter pairs", transitions)
    for k in range(2, 6):
        print("Discrete first surviving integral, orders", (k, k), discrete_integral(k))
    for r in (2, 4, 6, 8):
        enumerate_products(8, r)
        for n in (16, 64, 256, 1024):
            minimum, j = min((products(n, r, j), j) for j in range(n+1))
            print("Distinct tuples", n, r, "first minimizing minus count", j,
                  "minimum times N^(r/2)", minimum*n**(r//2))
