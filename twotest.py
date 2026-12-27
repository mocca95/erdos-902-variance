"""Finite check of the conditional reduction. No asymptotic inference."""
from itertools import combinations
def require(value):
    if not value:
        raise ArithmeticError


def check(m,n):
    A=frozenset(range(m))
    extra=frozenset(range(2*m,3*m-2*n))
    prim=[frozenset(s) for s in combinations(A,n)]
    def mirror(s):
        return frozenset(i+m for i in s)
    B=[s|mirror(A-s) for s in prim]
    C=[s|mirror(s)|extra for s in prim]
    pairs=0
    for s,b,c in zip(prim,B,C):
        require(len(b)==len(c)==m and len(A&b)==len(A&c)==n)
        for t,x,y in zip(prim,B,C):
            require(len(b&x)==len(c&y)==m-2*n+2*len(s&t))
            require(len(b&y)==n)
            lift=(t&s)|mirror(t-s)
            require(lift<=b and len(lift)==n)
            require(len(lift&c)==len(t&s))
            pairs+=1
    print(m,n,pairs)
if __name__=='__main__':
    for n in range(2,5):
        for m in (2*n,round(2.562183*n)):
            check(m,n)
