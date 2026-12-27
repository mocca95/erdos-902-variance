# Spectral bounds from stratified sampling in Schütte tournaments

Tony Montero Canete · 27 December 2026 · [Erdős problem 902](https://erdosproblemaday.com/problem/902)

A tournament on at least $n$ vertices has $S_n$ if every $n$ players have a common predecessor. Write $f(n)$ for its minimum possible order. Let $S$ be the skew sign matrix of a tournament of order $M$, with plus for wins, zero on the diagonal, acting by integration against the uniform probability measure. Its ordinary matrix in the standard basis is the sign matrix divided by $M$. Write $\nu_t$ for the least number of common predecessors over all $t$-sets. Suppose $M\ge n$ and, for fixed $u>0$,
$$
 \nu_t\ge M2^{-t}(1-t/n)^u\qquad (1\le t\le n/2).                 \tag{1}
$$
This holds at the record orders in [the earlier argument](reverse.md). At a minimum order $f(n)$ each predecessor set of $t$ targets induces an $S_{n-t}$ tournament by appending targets within it, and has at least $n-t$ members since otherwise one could append them all and pad. Thus (1) follows at record lows of $f(n)/(n^u2^n)$. There are infinitely many such lows for each $u>2$ by the classical upper bound.

**Theorem.** Under (1),
$$
   \|S\|_{2\to2}=O_u\left(\sqrt{\frac{\ln\ln n}{n}}\right).
                                                               \tag{2}
$$
There is also a simultaneous bound for arbitrary disjoint sets $A_i$ on one side and arbitrary disjoint sets $B_j$ on the other. Write $a_i,b_j$ for their positive masses and $s_{ij}$ for the mean sign on $A_i\times B_j$. If $(\min_i a_i)(\min_j b_j)\ge1/n$, then
$$
   \sum_{i,j}a_i b_j s_{ij}^2=O_u(1/n).                          \tag{3}
$$
The two collections can overlap one another. The result strengthens the uniform spectral bound in [the sampling note](channels.md) and does not resolve the growth of $f(n)$.

All integrals below use uniform probability. One may attach an independent uniform mark on $[0,1]$ to each draw and keep the sign kernel constant on the fibres. This allows arbitrary subdivisions of sets. The nonzero singular values are unchanged since the new operator first averages over marks.

## Sampling from several laws

Take $t\le n/2$ probability densities $w_1,\ldots,w_t$ with pointwise average one. Draw one independent target with each density. With repetitions allowed by padding, (1) gives
$$
 1-O_u(t/n)\le \int\prod_{i=1}^t(1+S w_i).
$$
Indeed, the product before averaging gives $2^t$ on common predecessors and is always nonnegative. Meanwhile $S1\le 1-2\nu_1/M=O_u(1/n)$. By $\ln(1+x)\le x-x^2/4$ on $(-1,1]$, the product is at most
$$
 \exp\left(O_u(t/n)-\tfrac14\sum_{i=1}^t(Sw_i)^2\right).
$$
If any factor vanishes the upper estimate is automatic. Since $1-e^{-x/4}\gg\min(x,1)$ for $x\ge0$, we obtain
$$
 \int\min\left(\sum_i(Sw_i)^2,1\right)=O_u(t/n).                 \tag{4}
$$

Let $0\le h_j\le1$ have pairwise disjoint supports of masses at most $b_j$, with $\sum_j b_j\le1$. Put $g_j=h_j/\sqrt{b_j}$ and $b=\min b_j$. We claim
$$
  \int\min\left(\sum_j(Sg_j)^2,b\right)=O_u(1/n).              \tag{5}
$$
If $b<16/n$ this is immediate. Otherwise take $t=\lceil4/b\rceil\le n/2$, and $k_j=\lfloor tb_j/2\rfloor$, so $b_j/4\le k_j/t\le b_j/2$. Define
$$
 R=\frac{1-\sum_j (k_j/t)h_j/b_j}{1-\sum_j(k_j/t)\int h_j/b_j},
 \qquad W_j=h_j/b_j+(1-\textstyle\int h_j/b_j)R.
$$
These are nonnegative densities since the first numerator is at least $1/2$. Use $k_j$ copies of $W_j$ and fill the remaining slots, at least $t/2$ of them, with $R$. The average density is one. Pointwise,
$$
 \sum_j(Sg_j)^2
 \le 2\sum_j b_j(SW_j)^2+2(SR)^2
 \le (8/t)\sum_i(Sw_i)^2 .
$$
Now $bt\le5$ and (4) gives (5). In particular $|Sg_j|\le\sqrt{b_j}$, so using (5) with a single set gives
$$
 \|Sh\|_2^2=O_u(d/n)
 \quad (0\le h\le1,\ |\operatorname{supp}h|\le d),               \tag{6}
$$
where $|\cdot|$ denotes probability mass.

## Two collections of sets

We prove a version of (3) allowing $f_i$ and $g_j$ between zero and $1/\sqrt{a_i}$ and $1/\sqrt{b_j}$ on their respective sets, vanishing elsewhere. Let $a=\min a_i$, $b=\min b_j$. Then
$$
 \sum_{i,j}|\langle f_i,Sg_j\rangle|^2
  = O_u\left(\frac1n+\frac{1}{n^2ab}\right).                     \tag{7}
$$
Indeed write $Q=\sum_j(Sg_j)^2$ and $E=\{Q>b\}$. By (5), $|E|=O_u(1/(nb))$ and $\int_{E^c}Q=O_u(1/n)$. The contribution from restricting the integral to $E^c$ satisfies the latter bound by orthogonality of the $f_i$ and their norms at most one. For the other part use skew symmetry, orthogonality of the $g_j$, and (6) to obtain
$$
 \sum_{i,j}|\langle 1_E f_i,Sg_j\rangle|^2
 \le \sum_i\|S(1_E f_i)\|_2^2
 \ll_u \sum_i \frac{|E\cap A_i|}{n a_i}
 \le \frac{|E|}{na}.
$$
The squared triangle inequality proves (7). Taking normalized indicators gives (3).

## Passing from rectangles to the operator norm

Take two nonnegative unit vectors $f,g$. Order the points by decreasing $f$, breaking ties with the marks. Let $A_i$ be the set of ranks between $2^{-i}$ and $2^{1-i}$ for each $i\ge1$. Write
$$
 f=\sum_{i\ge1} x_i f_i,\qquad
 x_i=2^{-i/2}\operatorname*{ess\,sup}_{A_i} f,\qquad
 0\le f_i\le 2^{i/2}1_{A_i}.
$$
Use zero on a block with $x_i=0$. Since $f$ on $A_{i+1}$ is at least the essential supremum on $A_i$, $\sum x_i^2\le2$. Do the same independently for $g=\sum y_j g_j$ on sets $B_j$. Put $H_{ij}=|\langle f_i,Sg_j\rangle|$ and $N=\lfloor\log_2 n\rfloor$. For $i+j>N$ use $H_{ij}\le 2^{-(i+j)/2}$ and $\sum_{i+j=m}x_i y_j\le2$ to bound the sum of $x_i y_j H_{ij}$ there by $O(n^{-1/2})$.

For $i+j\le N$, (7) gives the simultaneous bounds
$$
 \sum_{i\le k,\ j\le N-k} H_{ij}^2\ll_u 1/n
 \qquad(1\le k<N).                                               \tag{8}
$$
Multiply (8) by $x_k^2+1/N$ and sum over $k$. With
$$
 D_{ij}=\sum_{k=i}^{N-j}(x_k^2+1/N)
$$
this gives $\sum_{i+j\le N}D_{ij}H_{ij}^2\ll_u 1/n$. For fixed $j$, the sums $D_{ij}$ decrease from at most three to at least $1/N$. Hence
$$
 \sum_{i=1}^{N-j} x_i^2/D_{ij}\le 1+\ln(3N),
$$
by $1-v\le-\ln v$ applied to successive ratios and bounding the last term by one. Consequently
$$
 \sum_{i+j\le N}x_i y_j H_{ij}
 \le \left(\sum D_{ij} H_{ij}^2\right)^{1/2}
      \left(\sum x_i^2 y_j^2/D_{ij}\right)^{1/2}
 \ll_u \sqrt{\ln(3N)/n}.
$$
Splitting signed functions into positive and negative parts costs at most a factor two. This proves (2).

## The loss in the final passage

The factor $\sqrt{\ln N}$ is necessary for the deduction from (8) and the entrywise bound $H_{ij}\le 2^{-(i+j)/2}$ alone. Indeed set $n=2^N$, $h=\sum_{d=1}^{N-1}1/d$, and
$$
 H_{ij}=\frac{1}{\sqrt{nh}\,(N-i-j+1)}
 \quad (i,j\ge1,\ i+j\le N),
$$
with all other entries zero. For each fixed $k$ the rectangle in (8) contains at most $d$ entries with $N-i-j+1=d$, so the sum of squares is at most $1/n$. The entrywise bound holds as well. Testing with both vectors constant $1/\sqrt{N-1}$ on the first $N-1$ indices gives
$$
 \frac{Nh-(N-1)}{(N-1)\sqrt{nh}}\asymp \sqrt{\ln N/n}.
$$
This example concerns a scalar inequality only. Realizability of such matrices in a tournament is a separate question.

[The finite checks](strata.py) test the densities and the pointwise quadratic estimate leading to (5) with exact rational arithmetic on all 4,096 sign rows in one instance and on a further 2,500 cases with varying support sizes and a zero diagonal entry. They also check the rectangle sums and the test vector calculation for $2\le N\le49$. Neither argument relies on those computations.

OpenAI Codex (GPT-6) developed and drafted this proof under the submitter’s direction.
