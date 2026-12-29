# Mixing signal strengths in Schütte tournaments

Tony Montero Canete · 29 December 2026 · [Erdős problem 902](https://erdosproblemaday.com/problem/902)

Let $f(n)$ be the minimum order $M\ge n$ of a tournament where every $n$ vertices have a common predecessor. We obtain
$$
                 \liminf_{n\to\infty}\frac{f(n)}{n2^n}\ge .776636171875.
$$
This also holds for the geometric mean of the part sizes of a bipartite tournament in which both parts have at least $n$ players and every $n$ players in either part are beaten by one player in the opposite part. The order of growth remains open.

The [affinity proof](affinity.md) couples two responses at equal signal strength $v$. Here we choose two strengths **independently**, keeping opposite uniform reference signs. The cost of the posterior errors can then be bounded by the square of a weighted average of their norms. This uses the intersection bound between every pair of responses, even when drawn at different strengths.

## Set-up and estimates used

Keep the notation and finite-depth reduction of the affinity proof. Use $b_6=49.1985$, $b_7=98.9048$, $b_i=2b_{i-1}+d_i$, where
$$
 d_8=.50461,\qquad d_9=.50473,\qquad d_{10}=.50461,\qquad d_i=.50453\quad (i\ge11).
$$
A failure at the first fixed depth $i\ge8$ gives $m$ rows and a family of responses of size $k$ with every pair meeting in at least $(b_{i-2}-o(1))n$ rows. Write $X=m/n$, $Y=k/n$, $q=Y/X$, $r=1/X$, $w=q(1-q)$. We use finite ratios in probability estimates and their subsequential limits for the recurrence. At the limit $Y\ge b_{i-1}$, $X<b_i$, $\Delta=X-2Y\ge1/2$. Thus for all large $n$ we have $r\le1/198$ and $0\le 1-2q\le .505r$. Write
$$
 B=\ln2-\int_0^1\ln\frac{X-t}{X-Y-t}\,dt,\qquad \Lambda=Y^2/X-b_{i-2}.
$$

For $0\le v\le V=1.372$ put $u=\sqrt{2vr}$. With a uniform prior on responses $P$, the sign channel has likelihood ratio $\prod_j(1+uZ_j(P_j-q))$ relative to independent fair signs. Draw $Z$ from the reference tilted by the square root of the mixture likelihood ratio. Denote the posterior mean of $P-q\mathbf1$ given $Z$ by $h_v(Z)$ and the mean of $P_j-q$ omitting sign $j$ by $\delta_j$. Set $S(v)=\mathbb E\sum_j\delta_j^2/n$, $e_v=h_v-uwZ$.

We use (2), (3) and the sequential maximal coupling from the affinity proof, writing $\|U\|_*^2=\mathbb E\|U\|^2/n$, $[U,W]=\mathbb E\langle U,W\rangle/n$. In particular
$$
 I=\int_0^V S(v)\,dv\le2XB+o(1),\qquad
 \|e_v\|_*^2\le(1+.2r)S,\qquad
 [Z,e_v]\ge-u(.503S+.507\sqrt{rS}).
$$
At each fixed strength, couple $Z$ to independent fair signs $T$ in coordinate order. Put $D_j=\mathbf1_{Z_j\ne T_j}$ and $t_j=\mathbb E[Z_j\mid Z_{<j}]$. The earlier bounds give
$$
 \frac1n\sum_j\mathbb E D_j\le .251u\sqrt{XS},\quad
 \frac1n\sum_j\mathbb E |e_{v,j}|D_j\le .502u\sqrt{1+.2r}\,S,\quad
 \frac1n\sum_j\mathbb E t_j^2\le(.502u)^2 S .
$$
Here and below $S=S(v)$ in estimates for one strength.

## The posterior averaged over strengths

Conditionally on the joint past, the mismatch has probability $|t_j|/2$ and $T_j$ is fair. Even after fixing $T_j$ its probability is therefore at most $|t_j|$. Future fair signs are independent of this step and its past. Conditional Jensen now gives
$$
 \|\mathbb E[Z-T\mid T]\|_* \le 1.004u\sqrt S .
$$
Define $R_v(T)=\mathbb E[h_v(Z)\mid T]-uwT$. It follows that
$$
 \|R_v\|_*\le (1+.8r)\sqrt S,\qquad
 [T,R_v]\ge -u(1.51 S+.25\sqrt S).
$$
Indeed the norm coefficient is at most $\sqrt{1+.2r}+1.004u^2w$. For the second estimate, use $[T,e_v]\ge [Z,e_v]-2\sum_j\mathbb E |e_{v,j}|D_j/n$ and $[T,Z-T]=-2\sum_j\mathbb E D_j/n$. The two coefficients after factoring out $u$ are at most $.503+1.004\sqrt{1+.2r}$ and $.507\sqrt r+.502w\sqrt{2v}$ respectively.

Use the probability density $f(v)=(\sqrt v-a)_+/N$ on $[0,b^2]$, zero elsewhere, with $a=.924$, $b=1.17132$, and normalizing constant $N$. Put $M=\int f\sqrt v$, $J=\int f^2$, $H=\max f$. Thus $M=1.0920008\ldots$ and $J=2.5223935\ldots$. The shape comes from maximizing a quadratic ratio with numerator $c(\int f\sqrt v)^2-\Lambda(\int f)^2$ and denominator $\int f^2$. No optimality claim is needed.

For a given $T$, draw $v$ with density $f$, then $Z$ conditionally on $T$ at that strength, then a response from its posterior. Its centered mean given $T$ is
$$
 A(T)=\sqrt{2r}\,w M T+R(T),\qquad R=\int f(v)R_v\,dv .
$$
Use an independent draw given $-T$ for the second response. Both responses have size $k$, so the pairwise intersection bound gives
$$
 \Lambda+o(1)\ge-[A(T),A(-T)]
 \ge 2w^2 M^2+2\sqrt{2r}\,wM[T,R]-\|R\|_*^2 .
$$
Cauchy–Schwarz gives $\int f\sqrt S\le\sqrt{JI}$, and $\int f\sqrt v S\le bHI$. Consequently the right side is at least
$$
 .12499M^2-(1+.8r)^2 JI-rM b(1.51 H I+.25\sqrt{JI})
 \ge .12499M^2-(1+5.4r)JI-.033r.
$$
The last inequality uses $Mb/4<.33$ and $\sqrt z\le2.5z+.1$. Substituting the bound on $I$ proves
$$
 XB\ge\frac{.12499M^2-\Lambda-.033r}{2J(1+5.4r)}
$$
at the limit.

## Recurrence

Write $d=d_i$, $p=b_{i-1}-2b_{i-2}$, $e=d-\Delta\ge0$. As in the affinity proof, $\Lambda\le p/2-d/4+e/2+d^2r/4$. The same Taylor bound for the counting integral gives $XB\le d-.5-.12r-e$, since $(4/(1+.505r)^2-1)/24-.005/(2-r)>.12$. Define
$$
 C=\frac{.12499M^2-p/2+d/4}{2J},\qquad K=5.4C+\frac{.505^2/4+.033}{2J}.
$$
Then $XB\ge C-Kr-e/(4J)$. In each case $C>0$, $K<.12$, $4J>1$ and
$$
 C+.5+(.12-K)r_0-d>.000004,
$$
where $r_0=1/199,1/398,1/795,0$ for depths $8,9,10,\ge11$ respectively. These lower bounds on $r$ follow from $X<b_i$ at the first three depths. Thus the lower estimate exceeds the upper one. This proves the claimed induction on either side. Taking increasing fixed depths in the product inequality of the affinity proof yields $(b_{10}+.50453)/2^{10}=.776636171875$.

Run `make strengths affinity opposite tilt` for the [rational checks and finite example](strengths.py) that verify the numerical inequalities and enumerate three tilted laws with all pairs of coupled vectors. Only the rational comparisons enter the argument.

OpenAI Codex (GPT-6) developed and drafted this argument under the submitter's direction.
