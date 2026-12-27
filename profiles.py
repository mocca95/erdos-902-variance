"""Exact finite checks for the profile notes. Only the six large integer
comparisons enter the separation of the two asymptotic constants."""
from fractions import Fraction as R
from itertools import combinations, product
from math import prod
from certify import require


def recurrence():
    bounds = (1000, 2563, 5652, 11818, 24145, 48800, 98120)
    for y, x in zip(bounds, bounds[1:]):
        require(x-y > 1000)
        require(x**x * (x-y-1000)**(x-y-1000)
                < 2**1000 * (x-1000)**(x-1000) * (x-y)**(x-y))
    require(R(bounds[-1]+1000, 128000) == R(".774375") < R(".7766"))
    print("Six integer comparisons, upper bound 0.774375")
    for n, expected in [(4,[5,13,29,61]), (5,[6,15,33,69,141]),
                        (6,[7,18,40,84,172,348])]:
        sequence = [n+1]
        for _ in range(n-1):
            a = sequence[-1]
            k = next(x for x in range(2*a,2*a+n+1)
                     if x**x * (x-a-n)**(x-a-n) <= 2**n * (x-n)**(x-n) * (x-a)**(x-a))
            sequence.append(k)
        require(sequence == expected)
        print("Thresholds at n =", n, sequence)


def time_density(c, weights, power, t, J, O):
    # Evaluate at time s=log(power), so exp(s*w) is rational.
    rates = {i: power**w for i, w in enumerate(weights)}
    factors = {i: 1+c*(z-1) for i, z in rates.items()}
    arrive = {i: 1-1/u for i, u in factors.items()}
    last = {i: c*weights[i]*rates[i]/u**2 for i, u in factors.items()}
    density = sum(last[i]*prod(arrive[j] for j in J if j != i)
                  *prod(1-arrive[k] for k in range(len(weights)) if k not in J)
                  for i in J)
    # Comparison clocks have rates w_i only on O.
    other = sum(weights[i]/rates[i]
                *prod(1-1/rates[j] for j in J if j != i)
                *prod(1/rates[k] for k in O if k not in J)
                for i in J)
    beta = {i: R(weights[i])/(rates[i]-1) for i in J}
    h = {i: c*rates[i]/factors[i] for i in J}
    mean = sum(beta[i]*h[i] for i in J)/sum(beta.values())
    require(mean <= sum(h.values())/t)
    ratio = c**t * prod(rates[i] for i in O) * mean / (c*prod(factors.values()))
    require(density == other*ratio)


def point_masses(probs):
    p = [R(1)]
    for a in probs:
        p = [p[0]*(1-a)] + [x*a+y*(1-a) for x,y in zip(p,p[1:])] + [p[-1]*a]
    return p


def check_newton(probs):
    values = point_masses(probs)
    j = values.index(max(values))
    ratios = [R(k)*values[k]/values[k-1] for k in range(1,len(values))]
    require(all(x>=y for x,y in zip(ratios,ratios[1:])))
    lam = R(1) if j==0 else min(R(j+1),ratios[j-1])
    require(j<=lam<=j+1)
    reference = R(1)
    poisson = [reference]
    for k in range(1,len(values)):
        reference *= lam/k
        poisson.append(reference)
    require(all(p*poisson[j] <= q*values[j] for p,q in zip(values,poisson)))


def rounding(lengths, den):
    observed = [0]*len(lengths)
    # Offset (a+1/2)/den in units where a point spacing is one.
    for a in range(den):
        cursor = 0
        count = 0
        for j, width in enumerate(lengths):
            if (a-cursor) % den < width:
                observed[j] += 1
                count += 1
            cursor += width
        require(cursor//den <= count <= -(-cursor//den))
    require(tuple(observed) == lengths)


if __name__ == "__main__":
    recurrence()
    require(3**2*4**5 < 2**2*5**5)  # The 3/5 versus 2/5 example, also the uncorrected t=1 obstruction.
    a = b = h = 0
    for c, power in product((R(1,4),R(2,5),R(1,2)), (R(5,4),R(2),R(3))):
        for weights in ((1,1,1,1),(3,1,4,2),(1,3,2,3)):
            for O in ((0,1,2,3),(0,2,3)):
                for t in range(1,len(O)+1):
                    for J in combinations(O,t):
                        time_density(c, weights, power, t, J, O)
                        a += 1
    for probs in product((R(1,9),R(1,3),R(1,2),R(4,5)), repeat=6):
        check_newton(probs)
        b += 1
    for lengths in product(range(6),repeat=5):
        rounding(lengths,5)
        h += 1
    print("Exact clock density ratios", a)
    print("Newton comparisons for Bernoulli sums", b)
    print("Interval rounding laws", h)
