# A single law for spectral and distance bounds in Schütte tournaments

Tony Montero Canete · 27 December 2026 · [Erdős problem 902](https://erdosproblemaday.com/problem/902)

Let $t\ge1$ and assume every $t$-set in a tournament of order $M\ge t$
has at least $m\ge1$ common predecessors. Write $O_y$ for the
outneighbourhood of $y$, $L=\ln 2$, and $B=\ln(M/(m2^t))$.
The bound $B\ge0$ follows by successively appending a vertex of largest
outdegree among the current common predecessors. The sign matrix $S$ has
entries $1$ on wins, $-1$ on losses and zero on the diagonal. All weighted
operators below act on $L^2(p)$ with the indicated probability measure
$p$, so $(Sf)(y)=\sum_x p_x S_{yx}f(x)$.

## Spectral bound

There is one probability law $p$ on vertices such that
$$
 D(p\Vert\mathrm{Unif})\le B,\qquad
 \|S\|_{2\to2}\le 2t^{-1/2}+4\sqrt{B/t}.       \tag{1}
$$
This law can be taken to be the fixed point in the
[earlier sampling argument](strategy.tex).
The spectral assertion needs control of *both* directions of the
approximation to an edge distribution. A small relative entropy alone
does not give a small squared norm for its density.

Take $t$ independent targets $X_1,\ldots,X_t$ of law $p$,
and select a uniformly random common predecessor $Y$. Padding gives
at least $m$ choices even with repetitions. The map taking $p$ to
the law of $Y$ is continuous, so choose a fixed point by Brouwer's
theorem. Work throughout on the support of $p$. Set $a_y=p(O_y)$,
which is positive there, and let $K_y$ be the conditional law of $X_1$
given $Y=y$. Also put $K(y,x)=K_y(x)/p_x$ and
$W(y,x)=2\mathbf1_{x\in O_y}$. The normalized operator with kernel
one is denoted by $J$.

By exchangeability $Kf(Y)=\mathbb E[t^{-1}\sum_i f(X_i)\mid Y]$,
so independence and conditional Jensen give
$$
 \|K-J\|_{2\to2}\le t^{-1/2}.                                      \tag{2}
$$
For $k_y(x)=K(y,x)$ set
$$
 d_y=\sum_x p_x\big[k_y(x)\ln(k_y(x)/W(y,x))-k_y(x)+W(y,x)\big].
$$
Use the zero value at $(k,W)=(0,0)$ and the usual continuous extension
at $k=0<W$. The support of $K_y$ is contained in $O_y$.
In particular $d_y\ge0$. Since
$t I(Y;X_1)\le I(Y;X_1,\ldots,X_t)\le H(p)-\ln m$ by independence
and the uniform selection rule, and
$2\mathbb E_p a_Y=1-\sum_y p_y^2$, we have
$$
 D(p\Vert\mathrm{Unif})+t\sum_y p_y^2+t\mathbb E_p d_Y\le B.       \tag{3}
$$

Put $W'=W+\mathbf1_{x=y}$ and $R=(W'-K)_+$ entrywise. Replacing
$W$ with $W'$ in $d_y$ increases $d_y$ by exactly $p_y$, so the new
average divergence is at most $B/t$. For $0\le u\le v\le 2$,
$(v-u)^2\le 4(u\ln(u/v)-u+v)$ by the second derivative on $[0,v]$.
Consequently $\|R\|_{\rm HS}\le2\sqrt{B/t}$. For nonnegative $f,g$,
$$
 \langle f,Sg\rangle\le\langle f,(K-J)g\rangle+\langle f,Rg\rangle
 \le(t^{-1/2}+2\sqrt{B/t})\|f\|_2\|g\|_2.
$$
Antisymmetry gives the lower bound with the same constant. Splitting
both functions into positive and negative parts costs at most two by
Cauchy--Schwarz, proving (1).

## Consequence for one large ordinary subtournament

Suppose the tournament has $S_n$ and $M\le A n 2^n$ for a fixed $A$.
Take $t=n-1$ and $m=n+1$ for $n\ge2$. Indeed, if the common predecessors
of any $n-1$ vertices number at most $n$, pad them to $n$ and append
a player beating them all. The original common predecessors are nonempty
by padding the initial list, so this player is new and no common
predecessor remains. Thus $B\le\ln(2A)$.

There is a subset $R_0$ with $|R_0|\ge c_A M$, $c_A>0$, such that the
ordinary, unweighted sign matrix on $R_0$ has largest singular value
at most $C_A |R_0|/\sqrt n$. Indeed the vertices with
$p_y<1/(4M)$ have $p$-mass at most $1/4$. The positive part of
$\mathbb E_p\ln(Mp_Y)$ has integral at most $B+1/e$ by bounding its
negative part pointwise after changing to uniform measure.
Hence $1/4\le Mp_y\le e^{4(B+1/e)}$ on a set of $p$-mass
at least $1/2$. Apply the weighted norm bound there, multiplying
the test vectors by $p_y^{-1}$.

In particular any matrix of real rank $r$ approximating the signs on
that set has squared Frobenius error at least
$$
 |R_0|(|R_0|-1)-C_A^2 r |R_0|^2/n.
$$
Projecting onto its column space proves the assertion. This permits
arbitrary real entries in the approximation.

## Concentration of whole rows in the same law

For each $y$ put $P_y=\mathcal L(X_1,\ldots,X_t\mid Y=y)$,
$Q_y=p(\cdot\mid O_y)$ and $b_y=D(P_y\Vert Q_y^{\otimes t})$.
By the same entropy identity,
$$
 D(p\Vert\mathrm{Unif})+\mathbb E_p b_Y
 \le B + t\mathbb E_p\ln(2a_Y) \le B.
$$
The positive part of $\ln(2a_y)$ has integral at most
$(B+1/e)/t$. Indeed $p_y\le a_y^t/m$ by the rule of selection,
so $t\ln(2a_y)\ge\ln(Mp_y)-B$; integrate its negative part
and use $\mathbb E_p\ln(2a_Y)\le0$.
There is therefore a set $G$ of $p$-mass at least $1/2$ on which
$$
 \tfrac14\le Mp_y\le e^C,\quad |2a_y-1|\le C/t,\quad b_y\le C,
$$
for $C$ depending only on any fixed bound for $B$. To see this use
the lower cutoff above, Markov bounds with error $1/16$ each on
$(\ln(Mp_y))_+$, $t|\ln(2a_y)|$ and $b_y$, then enlarge $C$.
One can take $R_0=G$ in the preceding conclusion.

For $z\in G$, let $d(y,z)=p(O_y\triangle O_z)$.
For every fixed $0<d<1/2$,
$$
 p\{y\in G:d(y,z)\le d\text{ or }d(y,z)\ge1-d\}
 \le \exp[-t(L-h(d))+O_{B,d}(\sqrt t)],                         \tag{4}
$$
where $h(u)=-u\ln u-(1-u)\ln(1-u)$. At distances
$d\le K/t$ the right side can instead be
$2^{-t}t^{O_{B,K}(1)}$ for fixed $K$. All estimates are uniform
in the centre, and the same proof allows any template $O_z$ of
$p$-mass $1/2+O_B(1/t)$.

Indeed $Q_y(O_z)=(a_y+a_z-d(y,z))/(2a_y)$, so under $Q_y^{\otimes t}$
the empirical fraction of targets in $O_z$ is at least
$1-d-C'/\sqrt t$ or at most $d+C'/\sqrt t$ with probability
at least $1-e^{-2(C+1)}$, for suitable $C'$ by Hoeffding's inequality.
Under $P_y$ this event still has probability at least $1/2$
by binary data processing on its complement, since
$D(P_y\Vert Q_y^{\otimes t})\ge P_y(E^c)\ln(1/Q_y^{\otimes t}(E^c))-L$.
Average over $y$. Under the unconditional sample law the count has law
$\mathrm{Bin}(t,a_z)$, giving (4) by the binomial tail bound.
At distances $K/t$ one can instead allow a constant number of errors,
since their expectation is bounded under $Q_y^{\otimes t}$ and Markov
suffices. The resulting binomial tail is $2^{-t}t^{O_{B,K}(1)}$.
In particular, for $S_n$ with $t=n-1$, $m=n+1$ and $M\le A n 2^n$, each of these last neighbourhoods
in $G$ has only polynomially many vertices, with degree of the polynomial
depending on $A,K$.

## Simultaneous projections

For completeness the exact analogue of (2) holds at every degree.
Fix $1\le j\le t$. Let $H$ be the space of functions of $j$ targets
in $L^2(p^{\otimes j})$ whose average over any one input is zero
for every choice of the others. Then the operator
$T_j f(y)=\mathbb E[f(X_1,\ldots,X_j)\mid Y=y]$ on $H$ satisfies
$$
 \|T_j\|\le\binom tj^{-1/2}.
$$
Indeed, condition on $Y$ the average of $f$ over all $j$-subsets of
indices in increasing order. Distinct summands are orthogonal before
conditioning, by averaging over a coordinate present in just one.

If $F$ is any subset of the support of $p$, consider unit vectors
$u_y=(\mathbf1_{O_y}-a_y)/\sqrt{a_y(1-a_y)}$ and the span of
$u_y^{\otimes j}$ for $y\in F$. Its dimension satisfies
$$
 \dim\operatorname{span}\{u_y^{\otimes j}:y\in F\}
 \ \ge\ \binom tj\sum_{y\in F}p_y\left(\frac{1-a_y}{a_y}\right)^j.
$$
The squared Hilbert--Schmidt norm of $T_j$ restricted to that span
is at most its dimension divided by $\binom tj$. On row $y$ the
functional takes value $((1-a_y)/a_y)^{j/2}$ at the indicated unit
vector since every target is beaten. Summing its squared norms proves
the inequality. None of these bounds currently excludes order
$A n 2^n$ with a fixed sufficiently large $A$.

## The whole tournament at record orders

For this section assume the stronger multiplicities
$$
 \nu_t\ge M2^{-t}(1-t/n)^u\quad(0\le t<n)                         \tag{5}
$$
for some fixed $u>0$, where $\nu_t$ is the minimum number of common
predecessors over $t$-sets. The [record argument](reverse.md)
gives these for infinitely many minimum orders, unconditionally,
for any fixed $u>2$. Indeed take successive record lows of
$f(n)/(2^n n^u)$, which tends to zero by the classical upper bound.
Each common predecessor set of $t$ players induces an $S_{n-t}$
tournament by appending targets within it, and its size is at least
$n-t$ since otherwise one could append all of it and pad. Thus
$\nu_t\ge f(n-t)$, proving (5).

Here $p$ is **uniform** and $S$ denotes the operator with kernel
the sign matrix, so its ordinary matrix is the sign matrix divided
by $M$. Then
$$
 \|S\|_{2\to2}=O_u((\ln n)/\sqrt n).
$$
In fact, for any nonnegative $g$ of uniform $L^2$ norm at most one,
if $Sg\ge s>0$ throughout a set $F$ of uniform mass $b>0$, then
$$
 s\le C_u\sqrt{\ln(2/b)/(n b)}.                                  \tag{6}
$$
No boundedness assumption on $M/(n2^n)$ is used here.

To prove this choose $t=\lfloor c_u b n\rfloor$ with a sufficiently
small fixed $0<c_u<1/2$. We may suppose $c_u b n\ge2$, since
$|Sg|\le1$. Use $t$ uniform independent targets as before and
denote by $q$ the law of the uniform common predecessor $Y$. The
upper bound $2a_y\le1+C'_u/n$ follows from (5) at $t=1$ by
counting the indegree of $y$. We have for some fixed $C''_u>0$
$$
 M q_y\le M a_y^t/\nu_t\le \exp(C''_u t/n)\le1+b/2
$$
by decreasing $c_u$ if needed. Consequently $q(F)\ge b/2$.
Use $K,W',R$ as in the proof of (1), with $K$ only required on the
support of $q$. The average generalized divergence to $W'$ is
$$
 I(Y;X_1)-L-1+\sum_y q_y(2a_y+1/M)
 \le \ln(M/(\nu_t2^t))/t+C'_u/n+1/M=O_u(1/n).
$$
Here $I(Y;X_1)\le (\ln M-\ln\nu_t)/t$ by the same selection rule.
Also $M\ge n$ by the order hypothesis.
In particular $\sum_{y,x}q_y p_x R(y,x)^2=O_u(1/n)$.

Write $D=\ln(2/b)$, $H=\sqrt{t/D}$ and $h=\min(g,H)$. Truncation
costs at most $\mathbb E_p(g-h)\le1/H$ pointwise in $Sg$.
Averaging $Sh\le(K-J)h+Rh$ over $Y\in F$ costs $O_u(1/\sqrt{nb})$
for the $R$ term by Cauchy--Schwarz. For the other term, let
$Z=\sum_{i=1}^t(h(X_i)-\mathbb E_p h)$. By exchangeability the
conditional expectation of $(K-J)h(Y)$ given $Y\in F$ equals
$\mathbb E[Z\mid Y\in F]/t$. Independence gives
$\mathbb E e^{Z/H}\le e^{t/H^2}$ since $e^v\le1+v+v^2$
for $|v|\le1$ and $\mathbb E_p h^2\le1$.
Conditional Jensen therefore gives
$$
 \mathbb E[Z\mid Y\in F]/t\le (H/t)(\ln(1/q(F))+t/H^2)
 \le 2\sqrt{D/t}.
$$
Together these bounds give (6).

In decreasing order of the positive part of $Sg$, the value at
uniform quantile $b$ is at most the lesser of one and the right side
of (6). Integrate its square on $(0,1)$, splitting at $1/n$, to
obtain $\|(Sg)_+\|_2^2=O_u((\ln n)^2/n)$. Thus for nonnegative
$f,g$ of unit norm, $\langle f,Sg\rangle\le O_u((\ln n)/\sqrt n)$.
Use antisymmetry and split signs as in (1). This proves the claimed
operator norm bound on all vertices. It is a structural consequence at
the selected orders and leaves the general order of growth open.
