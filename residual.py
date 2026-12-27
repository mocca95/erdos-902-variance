"""Finite consistency checks and numerical examples for the companion notes.

Python 3.10+, standard library. The asymptotic proofs do not use this script.
"""
from fractions import Fraction as Q
from itertools import combinations
from math import comb, log


def require(condition):
    if not condition:
        raise ArithmeticError("check failed")


def p(m,k,t):
    return Q(comb(m-t,k),comb(m,k))


def F(x):
    return x*log(x)-(x-1)*log(x-1) if x>1 else 0.


def volume():
    a,b = 2.,3.
    for _ in range(60):
        x = (a+b)/2
        if F(x)-F(x-1)>log(2):
            a=x
        else:
            b=x
    def h(t):
        return -t*log(t)-(1-t)*log(1-t)
    t = 1/(a-1)
    J = F(a)-h(t)-(a-1)*h((1-t)/(a-1))
    print("Approximate root and private-pair exponent",f"{a:.10f}",f"{J:.10f}")
    for i,prob in [(3,.546),(4,.5191),(5,.5087),(6,.5041)]:
        x = sum(prob**(-j) for j in range(i))
        y = prob*(x-1)
        print("List",i,f"{prob:.4f}",f"{x:.5f}",f"{log(2)-F(x)+F(x-y):.9f}")


def counts():
    tests=0
    for n in range(2,13):
        for k in range(n+1,n+4):
            for m in range(2*k,4*k):
                pn=p(m,k,n)
                for t in range(n+1):
                    pt=p(m,k,t)
                    require(pt**n>=pn**t)
                    require(comb(m-t,n-t)*pn==comb(m-t-k,n-t)*pt)
                    tests+=1
                for s in range(n-2):
                    require(2**s*(n-2-s)>=n-2)
    print("Exact extension counts",tests)


def blocker():
    cases=0
    for m in range(6,14):
        for k in range(3,m//2+1):
            for n in range(2,k):
                total = comb(m,k)
                choices = comb(m-n,k)
                avg = Q(0)
                for j in range(n+1):
                    weight = Q(comb(n,j)*comb(m-n,k-j),total)
                    d = Q(comb(m-n-(k-j),k),choices)
                    require(d<=Q(m-n-(k-n),m-n)**k)
                    if m-n<2*k and not j:
                        require(d==0)
                    avg+=d*weight
                require(avg==p(m,k,k))
                cases+=1
    print("Exact blocker expectations",cases)


def xor():
    for m in [4,8,16,32]:
        for triple in combinations(range(m),3):
            hist={}
            for i in range(m):
                order=tuple(sorted(triple,key=lambda j:i^j))
                hist[order]=hist.get(order,0)+1
            require(4*sum(v*hist.get(z[::-1],0) for z,v in hist.items())==m*m)
        print("XOR order",m,"triples reversed with probability 1/4",comb(m,3))


if __name__=="__main__":
    volume()
    counts()
    blocker()
    xor()
