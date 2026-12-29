# Pairing unequal signal strengths in Schütte tournaments

Tony Montero Canete · 29 December 2026 · [Erdős problem 902](https://erdosproblemaday.com/problem/902)

Let $f(n)$ be the minimum order $M\ge n$ of a tournament where every $n$ vertices have a common predecessor. We obtain
$$
                 \liminf_{n\to\infty}\frac{f(n)}{n2^n}\ge .77663853515625.
$$
This also holds for the geometric mean of the part sizes of a bipartite tournament in which both parts have at least $n$ players and every $n$ players in either part are beaten by one player in the opposite part. The order of growth remains open.

The [affinity proof](affinity.md) couples two responses at equal signal strength $v$. We pair a strong observation with a weaker one, keeping opposite uniform reference signs. The gain comes from using the bound on the product of the two posterior errors across different parts of the signal interval. This uses the intersection bound between every pair of responses, even when drawn at different strengths.

## Set-up and estimates used

Keep the notation and finite-depth reduction of the affinity proof. Use $b_6=49.1985$, $b_7=98.9048$, $b_i=2b_{i-1}+d_i$, where
$$
 d_8=.50493,\qquad d_9=.50499,\qquad d_i=.50488\quad (i\ge10).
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

## Conditional mean given the fair signs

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

## Pairing unequal strengths

Take $v,z\in[0,V]$ with $\sqrt{vz}\le1.25$. Given $T$, draw independently two tilted vectors by the conditional coupling kernels at $v$ given $T$ and at $z$ given $-T$. Draw a response from each posterior, independently given the observations. The centered conditional mean of the first response given $T$ is $A_v(T)=\sqrt{2vr}\,wT+R_v(T)$ and that of the second is $A_z(-T)$. Write $S_v=S(v)$, $S_z=S(z)$. Since both responses have size $k$, the intersection bound gives
$$
 \begin{split}
 \Lambda+o(1)&\ge-[A_v(T),A_z(-T)]\\
 &\ge .12499\sqrt{vz}-(1+.8r)^2\sqrt{S_vS_z}
 -\frac r2\sqrt{vz}\big(1.51(S_v+S_z)+.25(\sqrt{S_v}+\sqrt{S_z})\big).
 \end{split}
$$
This uses $2w^2>.12499$, $2w\le1/2$ and Cauchy–Schwarz. The error $o(1)$ is uniform.

Write $d=d_i$, $p=b_{i-1}-2b_{i-2}$ and at the limit $e=d-\Delta\ge0$. At the limit $\Lambda\le p/2-d/4+e/2+d^2r/4$, by expanding $(X-\Delta)^2/(4X)$ and using $X\le 2b_{i-1}+d$. For any $0<a\le b$, put $K=1.61+2.67\sqrt{b/a}$. Using the finite $r$ on both sides gives
$$
 \sqrt{ab}\big(.12499\sqrt{vz}-p/2+d/4-e/2-.096r\big)
 \le \frac{1+Kr}{2}(a S_v+b S_z)+o(1).                                      \tag{1}
$$
Indeed use $2\sqrt{ab S_v S_z}\le a S_v+b S_z$, $\sqrt u\le2.5u+.1$ for $u\ge0$, and $\sqrt{ab}(S_v+S_z)\le\sqrt{b/a}(aS_v+bS_z)$. Here $(1+.8r)^2\le 1+1.61r$, $1.25(1.51+.25\cdot2.5)<2.67$, and $.505^2/4+1.25\cdot.025<.096$.

Pair the strengths by linearly interpolating through these points, divided by $1000$ in both coordinates, in the indicated order.
$$
 (1241,1241),\ (1284,1188),\ (1317,1125),\ (1342,1054),\
 (1358,974),\ (1367,888),\ (1372,796).
$$
The sum of coordinates is always at most $2.5$. On a segment from $(v_0,z_0)$ to $(v_1,z_1)$ let $a=v_1-v_0$, $b=z_0-z_1$, so $0<a\le b$. Along this segment set
$$
 h=.12499\frac{\sqrt{v_0z_0}+\sqrt{v_1z_1}}2-p/2+d/4.
$$
Apply (1) at $v=v_0+at$, $z=z_0-bt$, integrate over $0\le t\le1$ and divide by $1+Kr$. The geometric mean is concave, so its average is at least the mean of its endpoint values. The intervals for $v$ and $z$ across all segments partition $[.796,1.372]$ up to endpoints. Summing and taking limits with $I\le 2XB+o(1)$ gives
$$
 XB\ \ge\ \sum_{\rm segments}\sqrt{ab}\,\frac{h-e/2-.096r}{1+Kr}
 \ \ge\ C-Pr-De,
$$
where
$$
 C=\sum\sqrt{ab}\,h,\qquad P=\sum\sqrt{ab}\,(Kh+.096),\qquad D=\sum\sqrt{ab}/2.
$$
Each $h$ is positive, so we used $1/(1+Kr)\ge1-Kr$ on its term.

## Recurrence

The Taylor bound for the counting integral in the affinity proof gives $XB\le d-.5-.12r-e$, since $(4/(1+.505r)^2-1)/24-.005/(2-r)>.12$. In each case $P<.12$, $D<1$ and
$$
 C+.5+(.12-P)r_0-d>.000005,
$$
where $r_0=1/199,1/398,0$ for depths $8,9,\ge10$ respectively. These lower bounds on $r$ follow from $X<b_i$ at the first two depths. Thus the lower estimate exceeds the upper one. This proves the claimed induction on either side. Taking increasing fixed depths in the product inequality of the affinity proof yields $(b_9+.50488)/2^9=.77663853515625$.

Run `make paired affinity opposite tilt` for the [rational checks and finite example](paired.py) that verify the numerical inequalities and enumerate the coupling on four coordinates. Only the rational comparisons enter the argument.

## Limitation of the paired inequalities at large depth

Even retaining the pointwise intersection comparison in the argument above for all signal strengths at once cannot force the increment $X-2Y$ to exceed $.50499$ at every sufficiently large depth. This concerns the scalar tests only.

For this scalar example take $d=.50499$, $c_9=b_9$ and $c_j=2c_{j-1}+d$ for $j\ge10$. At $i\ge11$ use $X=c_i$, $Y=c_{i-1}$ and $\Lambda=Y^2/X-c_{i-2}$. Let $i$ grow. Then
$$
 \Lambda=d/4+d^2/(4X),\qquad XB=d-1/2+O(1/X).
$$
Indeed, the counting integrand minus $\ln 2$ is $\ln(1-t/X)-\ln(1+(d-2t)/X)=(t-d)/X+O(1/X^2)$ uniformly for $0\le t\le1$.

Define $g$ by linear interpolation at
$$
 (0,0),\quad (.8622,0),\quad (1.06829,.13335),\quad
 (1.11981,.17465),\quad (1.17133,.22624).
$$
At every pair of nodes $x,y$ one has $g(x)g(y)-xy/8+d/4>10^{-6}$. The expression is bilinear plus affine terms on each rectangle and therefore has the same bound throughout. Since $1.17133^2>1.372$, the profile $S(v)=g(\sqrt v)^2$ satisfies
$$
 \Lambda>\tfrac18\sqrt{vz}-\sqrt{S(v)S(z)}
 \quad(0\le v,z\le1.372).
$$
This is stronger than the scalar intersection estimate used before (1) in the paired proof. Meanwhile
$$
 \frac12\int_0^{1.372}S(v)\,dv
 \le \int_0^{1.17133}x g(x)^2\,dx < .004979 < d-.5.
$$
Thus the integral budget holds at all sufficiently large depths too. [Rational arithmetic](pairlimit.py) verifies the node and integral inequalities. The function $g$ does not purport to come from any posterior law or tournament.

OpenAI Codex (GPT-6) developed and drafted this argument under the submitter's direction.
