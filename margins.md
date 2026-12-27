# An exact threshold when only individual probabilities are retained

Tony Montero Canete · 27 December 2026 · [Erdős problem 902](https://erdosproblemaday.com/problem/902)

## Model

Start with $M$ active rows. In each of $n$ rounds a first player chooses a profile
$$
 0<c\le1/2,\qquad c\le b_y\le1,\qquad
 \sum_y D(b_y\Vert c)\le n\ln(1/(2c)). \tag{1}
$$
The second player chooses any law of a subset of the active rows, each active row $y$ being retained with probability at most $1-b_y$. This subset becomes the next active set. Both players may use all previous results. Can the first player force a positive probability of an empty final set against every second strategy?

This includes all profiles in the [finite criterion](clocks.md) applied to the full vertex set of a tournament of order $M\ge n$ with $t\le n$, because $m\le M2^{-t}$ by greedy halving and the correction term is nonnegative. Here we restrict the resulting profile to active rows only after computing the multiplicity on the full vertex set. Recomputing a larger multiplicity on a restricted set of targets would be a different test. The model also permits the constant profile $1/2$. The model only retains the individual conditional probabilities. It drops constraints including compatibility with a single tournament and the entropy and atom bounds on strategies. The second player can use laws which no tournament realizes, and the first player can choose profiles without having to implement them in a tournament.

## Finite threshold

Let $F(x)=x\ln x-(x-1)\ln(x-1)$ for $x\ge1$ with $F(1)=0$. For $z\ge1$ define $G(z)$ by
$$
 F(G(z))-F(G(z)-z)=\ln 2,\qquad G(z)>z+1.
$$
Indeed $F(x)-F(x-z)=\int_0^1\ln((x-u)/(x-z-u))\,du$ is strictly decreasing in $x$ for $x>z+1$, is greater than $\ln2$ at $2z$ and less at $2z+1$ (use the improper integral when $z=1$). The integrand at $x=2z+1$ is less than $\ln 2$ for $u<1$.

**Theorem.** For $n\ge4$, set
$$
 T_1=n+1,\qquad T_j=\lceil nG(T_{j-1}/n)\rceil \quad(2\le j\le n).
$$
The second player can prevent an empty final set on every path exactly when $M\ge T_n$.

**Rounding.** The second player can attain every required retention probability exactly while retaining at least the floor of their sum in every outcome. Concatenate half-open intervals of lengths $1-b_y$ and keep each row whose interval meets $U+\mathbb Z$, for a fresh uniform $U$ on $[0,1)$. Each interval has length at most one. The total number of hits is the floor or ceiling of the total length.

**Profile optimization.** For any $xn$ active rows, or any subset of that size, let $b$ be their average requested probability. Jensen gives $xD(b\Vert c)\le\ln(1/(2c))$. If $x>1$ then $b=1$ is impossible. When $xb>1$, maximizing the slack over $0<c\le b$ gives
$$
 F(x)-F(xb)\ge\ln2. \tag{2}
$$
Indeed the derivative has sign $xb-1-(x-1)c$, and the maximum at $c=(xb-1)/(x-1)$ equals $F(x)-F(xb)-\ln2$. Conversely, for $x>1$, $1<xb<x$ and strict inequality in (2), this maximizing $c$ is less than $1/2$ by positivity of the slack. Then constant $b$ on those rows and $c$ elsewhere satisfy (1).

**One round.** On any $n+1$ active rows, $x=1+1/n$ and $F(x)\le F(5/4)<\ln2$, the last inequality equivalent to $5^5<2^4 4^4$. Thus $xb\le1$ by (2), so rounding retains at least one row when there are at least $n+1$. With at most $n$ rows, take a fixed $b<1$ with $n(1-b)<1$ on those rows and $c$ elsewhere. For sufficiently small $c>0$ the profile is legal, since the coefficient of $\ln(1/c)$ in the divergence sum is less than $n$. An integer count of expectation less than one vanishes with positive probability.

**Induction.** Suppose $j\ge2$ rounds remain and write $z=T_{j-1}/n$. With $xn\ge T_j$ active rows, $x\ge G(z)$. If $xb>1$ then
$$
 F(x)-F(xb)\ge\ln2\ge F(x)-F(x-z).
$$
Hence $x(1-b)\ge z$. This conclusion also holds for $xb\le1$ since $x-z>1$. Rounding therefore keeps at least $T_{j-1}$ rows.

If $xn<T_j$, then $x<G(z)$. For $x<2$ the constant profile $1/2$ gives expected count less than $T_{j-1}$. For $x\ge2$ choose $0<z'<\min(z,x-1)$ with $F(x)-F(x-z')>\ln 2$. If $z<x-1$, this follows by continuity from $x<G(z)$. Otherwise take $z'$ close to $x-1$, using $F(x)\ge F(2)>\ln 2$. Now $b=1-z'/x$ is feasible by the converse above and the expected count is at most $nz'<T_{j-1}$. In either case there is positive probability to fall below the preceding threshold. Inductively the final set can be empty with positive probability. This proves both directions.

## Limiting constant

The counting recursion used by Mukunda, recalled in [the earlier bound](tilt.tex), gives $a_1=1$, $a_j=G(a_{j-1})$. As $2z<G(z)<2z+1$, the limit $A_*=\lim_j a_j2^{-j}$ exists and exceeds $a_j2^{-j}$ by at most $2^{-j}$.

We have $0<G'(z)<2$. Indeed with $X=G(z)$ and $L_1=F'(X),L_2=F'(X-z)$, implicit differentiation gives $G'=L_2/(L_2-L_1)$. The ratio $L_2/L_1$ is the average of $r(u)=(X-u)/(X-z-u)$ on $[0,1]$ weighted by $1/(X-u)$. Both functions increase. Thus $L_2/L_1\ge\int_0^1 r(u)\,du>\exp(\int_0^1\ln r(u)\,du)=2$. The first inequality follows by averaging products of differences, and the second is strict Jensen. Consequently $0\le T_j/n-a_j\le(2^j-1)/n$ by induction, so
$$
 A_*-2^{-n}\le T_n/(n2^n)\le A_*+(1-2^{-n})/n.
$$

For a rigorous separation from the tournament lower bound, take the list
$$
 (1000,2563,5652,11818,24145,48800,98120).
$$
For each consecutive pair $(y,x)$ the [integer checks](profiles.py) verify
$$
 x^x (x-y-1000)^{x-y-1000}<2^{1000}(x-1000)^{x-1000}(x-y)^{x-y}.
$$
This gives $F(x/1000)-F((x-y)/1000)<\ln2$ and hence $a_7<98.120$ by monotonicity of $G$. Thus
$$
 A_*<(98.120+1)/128=0.774375<0.7766.
$$
The threshold of the abstract game is below the [proved lower bound for tournaments](output/pdf/tilt.pdf). A proof relying only on these individual margins, even adaptively, therefore misses information already needed at the scale $n2^n$.

OpenAI Codex (GPT-6) developed this proof under the submitter's direction.
