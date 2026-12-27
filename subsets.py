"""Exact finite illustrations for restricted.md and localgame.md."""
from fractions import Fraction as R
from itertools import combinations, product
from math import comb, prod
from random import Random


def require(condition):
    if not condition:
        raise ArithmeticError("check failed")


def example(m, h, t, seed):
    rng = Random(seed)
    universe = tuple(range(m))
    wins = [set() for _ in universe]
    for i, j in combinations(universe, 2):
        if rng.randrange(2):
            wins[i].add(j)
        else:
            wins[j].add(i)
    counts = {T:sum(set(T) <= row for row in wins) for T in combinations(universe,t)}
    maxima = [0,0,0]
    totals = {}
    for H in combinations(universe,h):
        degrees = [len(row.intersection(H)) for row in wins]
        total = sum(comb(d,t) for d in degrees)
        vals = [counts[T] for T in combinations(H,t)]
        require(sum(vals) == total)
        maxima = list(map(max, maxima, (degrees.count(h),total,min(vals))))
        totals[H] = total
    # Lift the averages from h to h+1 on every subset. Each t-set occurs h+1-t times.
    for U in combinations(universe,h+1):
        inside = [counts[T] for T in combinations(U,t)]
        require(sum(totals[H] for H in combinations(U,h)) == (h+1-t)*sum(inside))
    print("M h t",m,h,t,"h-sets",len(totals),"max full/average/minimum",
          maxima[0],R(maxima[1],comb(h,t)),maxima[2])


def second_moments():
    count = 0
    for h in range(2,10):
        for t in range(1,h+1):
            # One fair row, two independent uniform t-subsets.
            direct = sum(comb(h,d)*R(comb(d,t),comb(h,t))**2 for d in range(h+1))/2**h
            expanded = sum(R(comb(t,j)**2,comb(h,j)) for j in range(t+1))/4**t
            require(direct == expanded <= (1+R(t,h))**t/4**t)
            count += 1
    print("Second moment comparisons",count)


def conditioned():
    # Finite conditioning experiment. For the proof the failure probability is
    # bounded analytically, without enumerating outcomes.
    target = [R(1,2),R(1,2),R(1,2),R(1,3),R(1,4),R(1,2),R(1,2),R(1,2)]
    loss = R(1,8)
    base = [(1-loss)*p for p in target]
    tests = [range(8),range(5),range(3,8)]
    denom = R(0)
    numer = [R(0)]*len(base)
    for bits in product(range(2),repeat=len(base)):
        prob = prod(p if v else 1-p for p,v in zip(base,bits))
        if all(abs(sum(bits[i]-base[i] for i in J)) <= R(5,2) for J in tests):
            denom += prob
            for i,v in enumerate(bits):
                numer[i] += v*prob
    require(1-loss <= denom < 1)
    require(all(observed/denom <= p for observed,p in zip(numer,target)))
    print("Probability retained by conditioning",denom)


if __name__ == "__main__":
    for m,h,t in [(9,4,2),(11,6,3),(15,6,3),(16,8,4)]:
        example(m,h,t,902)
    second_moments()
    conditioned()
