"""Exact certificate for tilt.tex. Run with Python 3.10+."""
from fractions import Fraction as R
from functools import lru_cache
from itertools import product
from math import factorial
from certify import F, log_bounds, require
from cascade import binary_kl, ce
from channel import cost_upper
from tiltdata import REFERENCE, TARGET, TESTS, DUAL

def row(numbers):
    return tuple(R(x,10**12) for x in numbers)

REF, GOAL = row(REFERENCE), row(TARGET)
L, HALF = log_bounds(R(2))[1], R(1,2)

def flow(i):
    return 1/REF[i], 1/(REF[i]-REF[i-1])

@lru_cache(None)
def mg(p,t):
    """Round up M(p,t) via an upper bound on the exponential."""
    require(0 < p < 1 and abs(t) <= 2)
    if not t:
        return R(0)
    e = sum(t**k/factorial(k) for k in range(1,23))+8*abs(t)**23/factorial(23)
    v = R(-(-((1+p*e)*10**18)//1),10**18)
    require(v > 0)
    high = log_bounds(v)[1] if v>=1 else -log_bounds(1/v)[0]
    return R(-(-((high-p*t)*10**17)//1),10**17)

@lru_cache(None)
def setup(j):
    i = j//2+3
    r,s = flow(i)
    l,scale,fine,e,f,theta,h,beta,eta,alpha,inside,A,outside,u,B,mu,*z = row(TESTS[j])
    require(min(l,scale,h,A,u,B)>0 and fine>=0 and len(z) in (4,5))
    delta = scale*l*s*(1-s)
    require(0<s-delta/2<s+delta/2<1)
    # Concavity of q(1-q)[e+f(q-1/2)].
    require(2*e>=3*abs(f))
    return i,r,s,delta,row(TESTS[j])

@lru_cache(None)
def channel(s,l,delta,fine,e,f,branch):
    @lru_cache(None)
    def corner(u,q):
        g=s+delta*(q-HALF)
        p = u*g if not branch else 1-u*(1-g)
        a = delta*u
        base = l*a-cost_upper(p,q,a)-l*l*s*(1-s)*(e+f*(q-HALF))/2
        return p,base
    def cover(x,y,v,w,depth):
        ps,margins = zip(*(corner(u,q) for u in (x,y) for q in (v,w)))
        gap = max(R(0),min(ps)-s,s-max(ps))
        q = min(w,max(v,HALF))
        margin = min(margins)+2*fine*gap**2/(q*(1-q))
        if margin>0:
            return 1,margin
        require(depth<22)
        m,b = (x+y)/2,(v+w)/2
        results = [cover(*i,*j,depth+1) for i in ((x,m),(m,y)) for j in ((v,b),(b,w))]
        return sum(k for k,_ in results),min(g for _,g in results)
    return cover(R(0),R(1),R(0),R(1),0)

def split(coeff):
    left,right = [],[]
    while coeff:
        left.append(coeff[0])
        right.append(coeff[-1])
        coeff = [(x+y)/2 for x,y in zip(coeff,coeff[1:])]
    return tuple(left),tuple(reversed(right))

def curves(j):
    i,r,s,delta,pars = setup(j)
    l,scale,fine,e,f,theta,h,beta,eta,alpha,inside,A,outside,u,B,mu,*z = pars
    a,b = flow(i-1)
    d = 1-a/b
    K = len(z)-1
    idx = range(K+1)
    inner,outer = [],[]
    for k in idx:
        q = R(k,K)
        q2 = R(k*(k-1),K*(K-1))
        q3 = R(k*(k-1)*(k-2),K*(K-1)*(K-2))
        cost = u*mg(r,z[k]/u)
        v = q-d
        v2 = q2-2*d*q+d*d
        # Coefficients of polynomial, -mu*(q-d), 1-q, (1-q)*A*mu*(q-d)/B.
        inner.append((cost+r*z[k]+alpha*v-A*b*mu*v2,-mu*v,1-q,A*mu*(v-q2+d*q)/B))
        gain = l*l*s*(1-s)*((e-f/2)*(q-q2)+f*(q2-q3))/2
        outer.append((cost-(s-r)*z[k]+beta*(q-HALF)-gain,l*(q-theta)-eta,z[k]))

    def pieces(data):
        return zip(*(split(coeff) for coeff in data))

    def verify_inside(data,depth):
        bound = []
        for v,t,w,wt in zip(*data):
            require(w>=0 and (w or wt==0))
            bound.append(v+A*mg(a,t)+(B*w*mg(b,wt/w) if w else 0))
        gap = inside-max(bound)
        if gap>0:
            return 1,gap
        require(depth<24)
        results = [verify_inside(x,depth+1) for x in pieces(data)]
        return sum(k for k,_ in results),min(g for _,g in results)

    def verify_outside(x,y,depth):
        def bound(X,Y,k,m):
            return X[0][k]+h*mg(s,-(X[1][k]+Y[2][m])/h)
        gap = outside-max((bound(x,y,k,m)+bound(y,x,m,k))/2 for k in idx for m in idx)
        if gap>0:
            return 1,gap
        require(depth<44)
        results = [verify_outside(y,piece,depth+1) for piece in pieces(x)]
        return sum(k for k,_ in results),min(g for _,g in results)
    data = tuple(zip(*outer))
    return verify_inside(tuple(zip(*inner)),0),verify_outside(data,data,0)

@lru_cache(None)
def cap_terms(j):
    i,r,s,delta,_ = setup(j)
    g0,g1 = s-delta/2,s+delta/2
    t = g0+delta*REF[i-2]/REF[i-1]
    return tuple(binary_kl(g,w) for w in (t,s) for g in (g0,g1))

def test_value(j,X,H,K,Z):
    i,r,s,delta,pars = setup(j)
    l,scale,fine,e,f,theta,h,beta,eta,alpha,inside,A,outside,u,B,mu,*z = pars
    a,b = flow(i-1)
    d = 1-a/b
    x,y,t = X[i],X[i-1],X[i-2]
    w = x-y
    cap = sum(v*p for v,p in zip(cap_terms(j),(y-t,t,w-Z+t,Z-t)))
    g = (s-r)*Z-s*t+theta*(r*x-s*w)
    return ((1+(len(z)-1)*u)*K[i]+(h+fine)*H[i]+(1+u)*(ce(r,x)-F(x,0))
            + Z*mg(r,l*(1-theta))+(x-Z)*mg(r,-l*theta)-l*g
            - beta*(Z-t-w/2)+y*inside+w*outside
            + A*(cap+ce(a,y)-F(y,0))+B*H[i-1]
            - alpha*(t-d*y)-eta*(1-s*w))

def budget(i,X,H,K):
    return L+ce(flow(i)[1],X[i]-X[i-1])-F(X[i],0)-H[i]-K[i+1]

def stage(n):
    w = row(DUAL[n])
    require(len(w)==n-1+2*(n-2) and min(w)>0)
    low = list(GOAL[:n])+[2*GOAL[n-1]+HALF]
    high = [0]+[(GOAL[n]+HALF)/2**(n-i)-HALF for i in range(1,n+1)]
    require(all(a<b for a,b in zip(low[1:],high[1:])))
    H,K = [R(0)]*(n+2),[R(0)]*(n+2)
    idx = range(2*(n-2))
    for j in idx:
        require(test_value(j,low,H,K,0)>test_value(j,low,H,K,1))
    for i in range(2,n+1):
        require(low[i]-high[i-1]>1)
        require(L+ce(flow(i)[1],high[i]-low[i-1])-F(low[i],0)<1)
    def total(X):
        vals = [budget(i,X,H,K) for i in range(2,n+1)]
        vals.extend(test_value(j,X,H,K,low[setup(j)[0]-1]) for j in idx)
        return sum(a*b for a,b in zip(w,vals))
    for vector,start in ((H,2),(K,3)):
        for i in range(start,n+1):
            baseline = total(low)
            vector[i] = R(1)
            if total(low)<baseline:
                vector[i] = R(0)
    values = [total([0]+list(corner)) for corner in product(*zip(low[1:],high[1:]))]
    margin = -max(values)
    require(margin>0)
    print("stage",n,"corners",len(values),"margin floor in 1e-10 units",int(margin*10**10))

if __name__=="__main__":
    require(GOAL[1]==1 and F(GOAL[2],0)-F(GOAL[2]-1,1)>L)
    for j in range(len(TESTS)):
        i,r,s,delta,pars = setup(j)
        l,scale,fine,e,f = pars[:5]
        both = [channel(s,l,delta,fine,e,f,branch) for branch in range(2)]
        results = both+list(curves(j))
        print("test",j+1,"pieces",*(k for k,_ in results),
              "margin floor in 1e-14 units",int(min(g for _,g in results)*10**14))
    for n in range(3,8):
        stage(n)
    require((GOAL[7]+HALF)/128==R(7766,10000))
