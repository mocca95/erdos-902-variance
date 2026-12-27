"""Directed rational intervals for the binary channel comparison in positive.md."""
from fractions import Fraction as R
from certify import F, log_bounds, require
from cascade import binary_kl


def kl_lower(p,q):
    # log_bounds expects arguments at least one.
    def lower(x):
        return log_bounds(x)[0] if x>=1 else -log_bounds(1/x)[1]
    return p*lower(p/q)+(1-p)*lower((1-p)/(1-q))


if __name__=="__main__":
    lo,hi=R("2.562183"),R("2.562184")
    small,large=1/hi,1/lo
    b=1/(hi-1)
    u=R("0.59")
    require(F(lo,0)-F(lo-1,1)>log_bounds(R(2))[1])
    require(F(hi,1)-F(hi-1,0)<log_bounds(R(2))[0])
    require(0<(1-u)*small<(1-u)*large<small<large<b<1)
    require(b>u and large<R(1,2))
    gap=kl_lower(b,large)-binary_kl((1-u)*small,large)
    require(gap>R("0.00052"))
    require((1-u)*large<(3-hi)/2)
    print("Scalar margin floor in 1e-10 units",int(gap*10**10))
    print("Overlap coefficient < 0.161")
    require((1-u)*large<R(".161"))
