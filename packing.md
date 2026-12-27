# Many changes in arbitrary positions

Tony Montero Canete · 27 December 2026 · [Erdős problem 902](https://erdosproblemaday.com/problem/902)

Put $L=\ln 2$, $\lambda=M2^{-n}$. A tournament has $S_n$ if every $n$-set of targets has a common predecessor. The distance is the number of differing games. All probability statements refer to a fair independent tournament on $M$ vertices.

**Theorem.** For every fixed $A>0$, there is $c_A>0$ such that at every order $n\le M\le An2^n$, with probability tending to one every tournament with $S_n$ has distance at least $c_A M^2$.

**Growing parameters.** More generally let $b=0$ or $1$, $2^n\le M$, $\ln M=Ln+O(\ln n)$, $3\le r\le(1-\epsilon)n$, $p=2^{-r}$, $d=1-(r+1)p$, and $j=n-r-b$. Fix $\eta>0$. Assume for fixed $\epsilon>0$
$$
 m=\lceil(1+\eta)2^{r+b}\lambda\rceil,\qquad
 mp/(rd)\le(1-\epsilon)\ln M .
$$
Assume either $r\to\infty$ or $mp/(rd)\le(\ln M)/4$. With high probability the distance to every $S_n$ tournament is at least
$$
 c_\eta\frac{n^b M^2}{\lambda r^2 2^{r+b}} .
$$
For $\lambda\le An$ take $b=1$, $\eta=1$ and any sufficiently large constant $r$ depending on $A$. For $M<2^n$ the property is impossible by greedy halving. If $\lambda/n\to\infty$ and $\lambda\le (L-\delta)n^2$, take $b=0$ and $r=\lceil(1+\delta')\lambda/(nL)\rceil$ for fixed sufficiently small $\delta'>0$ and $0<\eta<\delta'$. The variant $b=1$ applies up to $\lambda<(L/2-\delta)n^2$ with the corresponding factor two in the choice of $r$.

## A uniform supply of disjoint tests

Claim that, with high probability, for every set $C$ of $m$ players one can find $M/(100r^2)$ pairwise disjoint $r$-sets outside $C$ having no predecessor in $C$. Here $m\le M2^{-\epsilon n+O(1)}$, so the complement has size $N\sim M$.

Fix $C$. Its games against the complement give independent fair signs in an $m$ by $N$ matrix, with one for a win by the row. For each $r$-subset $T$ of columns give it weight $W_T$ equal to the product over the rows of the following function of the $r$ signs
$$
 w(x)=1-\frac{\mathbf1_{x=\mathbf1}-p(1+\sum_a x_a)}{d}.
$$
The weight is zero for an all-positive row and otherwise positive since $2rp<1$. The row factor has mean one and its conditional mean given any single sign is also one. More generally, expand $\mathbf1_{x=\mathbf1}=p\prod_a(1+x_a)$. Orthogonality of sign monomials gives, for $h=|T\cap U|$,
$$
 \mathbb E W_T W_U=\left(1+\frac{p^2(2^h-1-h)}{d^2}\right)^m .
$$
Indeed precisely the monomials of size at least two supported on the shared coordinates occur in both expansions. This equals one when $h=0,1$. For $h\ge2$ its logarithm is at most $(1-\epsilon)h\ln M$ by monotonicity of $(2^h-1-h)/h$ and the assumed bound at $h=r$.

For independent uniform $T,U$, $\Pr(h\ge k)\le(r^2/N)^k$. Therefore
$$
 \mathbb E_{T,U}\mathbf1_{h\ge2}\mathbb E W_T W_U=o(1/M).
$$
For details take constant $k_0>3/\epsilon$. Terms $h\ge k_0$ sum to $O(M^{-2})$ by the geometric estimate. For $2\le h<k_0$ and $r\to\infty$ the joint moment is $M^{o(1)}$, since $mp=O(r\ln M)$ and $rp=o(1)$. Under the alternative stronger bound on $mp/(rd)$ all terms $h\ge2$ contribute at most $M^{-3/2+o(1)}$ in total by the geometric estimate.

Consequently $Z=\mathbb E_T W_T$ has mean one and variance $o(1)$. The expected value of $Y=\mathbb E_{T,U}\mathbf1_{h\ge1} W_TW_U$ is at most $(1+o(1))r^2/N$. With probability at least $1/2$ we have both $Z\ge1/2$ and $Y\le4r^2/N$. Under the probability law proportional to $W_T$, two independent draws intersect with probability $Y/Z^2\le16r^2/N$. There must be a family of at least $N/(16r^2)$ pairwise disjoint positive-weight sets. To see this, among all laws on the support minimizing the intersection probability take one with least support. If two distinct intersecting sets have positive masses, keeping their sum fixed makes the objective affine in the first mass. Moving to an endpoint would contradict minimality. The support thus consists of disjoint sets and the objective is at least its reciprocal size.

The maximum number of disjoint tests having no predecessors in $C$ changes by at most one upon changing one full column. Its expectation is at least $N/(32r^2)$. The bounded differences inequality gives failure probability $\exp(-\Omega(N/r^4))$ for the claim with $M/(100r^2)$. Union over the at most $M^m$ sets $C$ proves the claim.

## Weighted halving

For any final tournament let $e$ count changed games and $d_i$ count those incident to vertex $i$. Give each row weight
$$
 a_i=1+\eta M d_i/(2e)
$$
when $e>0$, and one when $e=0$. Starting with every row active, choose one target in the active set having at most half its weight in active predecessors, and replace the active set by these predecessors. Such a target exists by averaging with probabilities proportional to weights and using antisymmetry. If the final tournament has $S_n$ we can repeat $j$ times. The final active set $D$ has size at most $m$ and
$$
 \sum_{i\in D}d_i\le 2(1+\eta)e 2^{-j}/\eta .
$$
Pad $D$ arbitrarily to a set $C$ of size $m$. Take the disjoint tests from the claim. Each of them originally has no predecessor in $D$. In the final tournament, together with the $j$ targets it must have at least $n^b$ predecessors, all in $D$. For $b=1$, any test of at most $n-1$ players must even have $n+1$ predecessors. Otherwise a single additional target beating all the predecessors destroys the property, and such a target exists by padding. Each new win over a test costs a reversal between its predecessor in $D$ and one of its members. The tests are disjoint and avoid $D$, so these costs are distinct. Thus
$$
 2(1+\eta)e 2^{-j}/\eta\ge n^b M/(100r^2).
$$
This gives the claimed bounds.

The result controls every change to a typical tournament. The distance bound alone does not establish whether an $S_n$ tournament exists at a given order.
