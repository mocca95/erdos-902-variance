"""Finite diagnostics for the rate function and the central layer."""
from collections import Counter
from fractions import Fraction as F
from itertools import combinations, product
from math import comb, log

if not __debug__:
    raise RuntimeError('Run without -O')


def logarithm(z, terms=40):
    """Two rational bounds, only used for 0 < z <= 1."""
    v = (1-z)/(1+z)
    assert 0 <= v < 1
    upper = -2*sum(v**(2*i+1)/(2*i+1) for i in range(terms))
    return upper - 2*v**(2*terms+1)/(2*terms+1)/(1-v*v), upper


def constants():
    # The optimum for both first and second moments at full length.
    a, b = [F(i, 10**12) for i in (203187869979, 203187869980)]
    assert logarithm(a)[1]+2*(1-a) < 0 < logarithm(b)[0]+2*(1-b)
    lo = a+logarithm(1-b)[0]/2
    hi = b+logarithm(1-a)[1]/2
    assert F(8961969527, 10**11) < lo < hi < F(8961969528, 10**11)
    assert F(60352748528, 10**11) < -logarithm(F(1,2))[1]-hi
    assert -logarithm(F(1,2))[0]-lo < F(60352748529, 10**11)
    print('Certified 0.08961969527 < G < 0.08961969528')
    print('Certified 0.60352748528 < ln 2 - G < 0.60352748529')


def binomial_pairs():
    # Verify the exact central-pair probabilities by independent enumeration.
    tests = 0
    for n in range(1,5):
        data = Counter((s.count(0),s.count(1),s.count(2),s.count(3))
                       for s in product(range(4), repeat=2*n)
                       if s.count(0)+s.count(1)==s.count(0)+s.count(2)==n)
        for p in ((1,1,1,1), (2,1,1,2), (1,2,2,1), (2,3,4,5)):
            total = sum(v*p[0]**a*p[1]**b*p[2]**c*p[3]**d
                        for (a,b,c,d),v in data.items())
            target = comb(2*n,n)*sum(comb(n,k)**2*(p[0]*p[3])**k*(p[1]*p[2])**(n-k)
                                      for k in range(n+1))
            assert total == target
            tests += 1
    print('Central counts checked:', tests)


def group_examples():
    # Check the pattern probabilities on distinct lists for fixed part sizes.
    tests = 0
    for blocks, wins in [((3,5),(3,1)), ((2,4,2),(0,2,2)), ((3,2,3),(2,0,2))]:
        m = sum(blocks)
        starts = [sum(blocks[:i]) for i in range(len(blocks))]
        choices = [tuple(combinations(range(a,a+b),c)) for a,b,c in zip(starts, blocks, wins)]
        rows = [set().union(*parts) for parts in product(*choices)]
        assert all(len(s)==m//2 for s in rows)
        for n in range(1,5):
            for T in combinations(range(m),n):
                counts = Counter(tuple(i in row for i in T) for row in rows)
                for word in product((False,True),repeat=n):
                    predicted = F(1)
                    for a,b,c in zip(starts,blocks,wins):
                        bits = [x for i,x in zip(T,word) if a <= i < a+b]
                        predicted *= F(comb(b-len(bits), c-sum(bits)) if c>=sum(bits) else 0,
                                       comb(b,c))
                    assert predicted == F(counts[word],len(rows))
                    tests += 1
    print('Part-wise pattern calculations checked:', tests)


def erasure_check():
    # The optimal tilt leaves exactly the stated moment term after accounting
    # for the probability of J=h. These are floating point diagnostics only.
    runs = 0
    for p,r,h in product(range(1,11), (1.25,1.5,2,3,4,7), range(1,10)):
        x = p/20
        gamma = h/10
        w = 1/(2*(1-x))
        C = 2**(r-1)*(w*(x**r+(1-x)**r)+1-w)
        alpha = gamma/(gamma+(1-gamma)*C)
        d = gamma*log(gamma/alpha)+(1-gamma)*log((1-gamma)/(1-alpha))
        assert abs(log(1-alpha+alpha*C)+d-gamma*log(C)) < 1e-12
        runs += 1
    print('Floating point erasure tilts checked:', runs)


if __name__ == '__main__':
    constants()
    binomial_pairs()
    group_examples()
    erasure_check()
