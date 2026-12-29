"""Exact check of a profile for the limiting paired inequalities."""
from fractions import Fraction as Q
from itertools import product

if not __debug__:
    raise RuntimeError("Run without -O")

d = Q(".50499")
nodes = [(Q(x,100000), Q(y,100000)) for x,y in
         [(0,0), (86220,0), (106829,13335), (111981,17465), (117133,22624)]]
assert nodes[-1][0]**2 > Q("1.372")
gap = min(g*h-x*y/8+d/4 for (x,g), (y,h) in product(nodes,repeat=2))
assert gap > Q(".000001")
print("Smallest node gap", gap)
# Simpson's rule is exact on each segment for the cubic x*g(x)^2.
area = sum((y-x)*(x*g*g+y*h*h+(x+y)*(g+h)**2/2)/6
           for (x,g),(y,h) in zip(nodes,nodes[1:]))
assert area < Q(".004979") < d-Q(".5")
print("Integral over the extended interval", area)
