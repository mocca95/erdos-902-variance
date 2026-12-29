# The spectrum of game results after a randomized message

Tony Montero Canete · 29 December 2026 · [Erdős problem 902](https://erdosproblemaday.com/problem/902)

A tournament has $S_n$ if it has at least $n$ players and every $n$ of them have a common predecessor. Let $f(n)$ denote the least order of such a tournament.

Write $S(y,x)$ for the sign of a game, with $+1$ for a win by $y$,
$-1$ for a loss and zero on the diagonal. Suppose that every list
of $t\ge2$ targets has at least $m_0\ge 1$ common predecessors in a
tournament of order $M$. Use natural logarithms and write
$$
 B=\ln\frac{M}{m_0 2^t}.
$$
For $S_n$, $n\ge3$, we may take $t=n-1$ and $m_0=n+1$. If there
were at most $n$ common predecessors, append a target beating them
all, using $S_n$ and padding. Padding also allows repetitions.

**Theorem.** There is one probability law $p$ on the vertices with
$D(p\Vert\mathrm{Unif})\le B$ with the following property.
Draw $Y,X$ independently from $p$ and send a finite label $U$ by
any randomized channel from $Y$. Even allowing any choice of diagonal
entries in $[-1,1]$, put $s_y=S(y,\cdot)\in L^2(p)$ and define
the positive operator
$$
 C_u h=\mathbb E[\langle h,s_Y\rangle s_Y\mid U=u].
$$
Write $\lambda_{uj}$ for its eigenvalues. They are the squared
singular values of the matrix
$(\sqrt{\Pr(Y=y\mid U=u)} S(y,x)\sqrt{p_x})_{y,x}$.
Then
$$
 \boxed{\displaystyle
 \mathbb E\sum_j\frac{(t\lambda_{Uj})^2}{1+t\lambda_{Uj}}
       \le4000\big(8B+I(Y;U)\big).}                                 \tag{1}
$$
This works simultaneously for every label channel and diagonal.

**Real rank.** For each $u$ let $R_u$ be any real matrix of rank
at most $d_u$ and put
$$
 g_u=\left(1-\mathbb E[(S(Y,X)-R_u(Y,X))^2\mid U=u]\right)_+.
$$
It follows that
$$
 t^2\mathbb E\frac{g_U^2}{t+d_U}\le 65000\big(B+I(Y;U)\big).         \tag{2}
$$
Indeed, the projection onto the span of the rows of $R_u$ captures
at most the sum of the $d_u$ largest eigenvalues of $C_u$. Since
$1-\mathrm{tr}(C_u)\le b_u:=\mathbb E[p_Y\mid U=u]$, we have
$g_u\le b_u+\sum_{j\le d_u}\lambda_{uj}$ in decreasing order.
By Cauchy–Schwarz and $\mathrm{tr}(C_u)\le1$,
$$
 t^2 g_u^2/(t+d_u)\le 2t b_u+2\sum_j(t\lambda_{uj})^2/(1+t\lambda_{uj}).
$$
Use (1) and $t\mathbb E b_U\le B$ from (3) below.
In particular, if the mean square error is at most $1-\delta$,
Cauchy–Schwarz gives
$$
 (t+\mathbb E d_U)(B+I(Y;U))\ge\delta^2 t^2/65000.
$$
For example, if $M=O(n2^n)$ and $S_n$ holds, a message costing
$O(\ln n)$ nats still requires expected rank
$\Omega_\delta(n^2/\ln n)$ for any fixed saving $\delta>0$.

**Opponent classes.** The theorem also controls the statistic from
[the Poisson count test](counts.md). We take the sampling parameter equal to $t$ here, in place of its $t/2$. Given $u$,
classify the independent opponent $X$ by any channel using fresh randomness given $(u,X)$, into classes
$c$ of positive masses $v_c$. For the diagonal choice $-1$,
put $z_c=t v_c\mathbb E[(2\Pr(Y\to X\mid Y,U=u,c)-1)^2\mid U=u]$,
where the inner probability is evaluated at a given $Y$.
The conditional expectation map from $L^2(p)$ to $L^2(v)$ taking
a function of $X$ to its mean given the class is a contraction $A$.
The $z_c$ are the diagonal entries of $t A C_u A^*$ in the
normalized class indicator basis. The eigenvalues of this matrix
are bounded in decreasing order by $t\lambda_{uj}$, with zeros
appended as necessary, since $A^*A\preceq\mathrm{Id}$. By convexity
and monotonicity of $z^2/(1+z)$ on $z\ge0$, the sum of this
function over the diagonal entries is bounded by the same sum over
$t\lambda_{uj}$. Indeed each diagonal entry is a convex combination
of eigenvalues with weights given by squared entries of an
orthogonal matrix. Thus $\mathbb E\sum_c z_c^2/(1+z_c)$ has
the same upper bound as (1).

The proof correlates two halves of a sample. Given the winning row,
each observation should have a mean carrying the signal from that
row. Without the row, the first half should have little power to
predict the second. Randomly masking observations reconciles these
two comparisons even for unbounded projections.

## Sampling and projections

The independent opponent $X$ of the theorem is separate from the targets below. Sample $X_1,\ldots,X_t$ independently from $p$ and take $Y$ uniformly
among their common predecessors. As in [the sampling argument](channels.md),
choose a Brouwer fixed point of the continuous map taking the input
law to the law of $Y$. Use fresh randomness to give $Y$ its label.
Write $P_y$ for the conditional law of the sample given $Y=y$,
$O_y$ for its winning set, $a_y=p(O_y)$ and $Q_y=p(\cdot\mid O_y)$.
On the positive support $a_y>0$. We have
$$
 D(p\Vert\mathrm{Unif})+\mathbb E D(P_Y\Vert Q_Y^{\otimes t})
 \le B+t\mathbb E\ln(2a_Y).
$$
Indeed, the density of $P_y$ relative to $Q_y^{\otimes t}$ at an
observed list with $N_*$ common predecessors is
$a_y^t/(p_y N_*)$. Use $N_*\ge m_0$ and take logarithms.
Since $\mathbb E 2a_Y=1-\sum_y p_y^2$ and
$\ln x\le x-1-(x-1)^2/4$ for $0<x\le2$, it follows that
$$
 D(p\Vert\mathrm{Unif})+\mathbb E D(P_Y\Vert Q_Y^{\otimes t})
    +t\sum_y p_y^2+(t/4)\mathbb E(2a_Y-1)^2\le B.                    \tag{3}
$$
The logarithm comparison follows by differentiating the difference,
whose derivative is $(x-1)(1/x-1/2)$.

In $L^2(p)$ take any orthonormal basis. Write $f(x)$ for the vector
of its values at $x$ and $\mu=\mathbb E_p f$. Thus
$\mathbb E_p f f^T=\mathrm{Id}$ and $\|f(y)\|^2=1/p_y$ on the
positive support. In this basis the coefficient vector of $s_y$ is
$$
 b=b_y=2a_y\mathbb E_{Q_y}f-\mu+(1+S(y,y))p_y f(y).
$$
The matrix of $C_u$ is $\mathbb E[b b^T\mid U=u]$.

## Masking each observation

Assume $t\ge2$. At each time $i$, given $Y=y$, $U=u$ and all
preceding targets and mask bits, let $R$ be the conditional law
of $X_i$. It is $P_y(X_i\in\cdot\mid X_{<i})$ because the label
uses independent randomness given $Y$, and earlier masks use only
the past and $Y$. After drawing $X_i=x$, generate a bit $W_i$
with probability
$$
  \Pr(W_i=1\mid y,u,\text{past},x)
    =a_y\min(1,Q_y(x)/R(x)).
$$
The ratio is needed only for $R(x)>0$. Set $Z_i=2W_i f(X_i)-\mu$.

Let $d_i=D(R\Vert Q_y)$, and for each $u$ write
$$
 K_{1u}=\mathbb E\left[\sum_{i=1}^t (d_i+p_Y)\ \middle|\ U=u\right],
 \qquad
 K_{0u}=D(\mathcal L(X^t,W^t\mid U=u)
                   \Vert(p\otimes\mathrm{Fair})^{\otimes t}),
 \qquad K_u=K_{1u}+K_{0u},
$$
where $\mathrm{Fair}$ is a uniform bit. By the chain rule
$\mathbb E K_{1U}=\mathbb E D(P_Y\Vert Q_Y^{\otimes t})+t\sum_y p_y^2$.

For nonnegative $s,q$ the divergence summand satisfies
$$
 s\ln(s/q)-s+q\ge\frac{(s-q)^2}{2\max(s,q)}
$$
by integrating the second derivative $1/s$, with the usual boundary
conventions. For $c=\min(1,Q_y(x)/R(x))$ the divergence of a bit
of mean $a_y c$ from a fair bit is at most
$(2a_y c-1)^2\le 2(2a_y-1)^2+2(1-c)^2$. The first bound is
$D\le\chi^2$, and the second uses $2a_y c-1=(2a_y-1)c+(c-1)$.
Averaging $(1-c)^2$ over $R$ costs at most $2d_i$ by the summand
bound on $R>Q_y$. Before adding the bits, the expected conditional
divergence of the targets to $p^{\otimes t}$ given $U$ is
$I(X^t;U)\le I(Y;U)$. Charging the bits after revealing $Y$
can only increase their conditional divergence to fair bits.
Thus (3) yields
$$
 \mathbb E K_U\le I(Y;U)+5\mathbb E K_{1U}
                    +2t\mathbb E(2a_Y-1)^2\le I(Y;U)+8B.             \tag{4}
$$

## Means with and without the winning row

Let $\mathcal F_{i-1}$ consist of the label and all observations
and bits through step $i-1$. Given $Y=y$ as well, the second
moment matrix of $Z_i+\mu$ is bounded above by
$$
 4a_y\sum_x\min(R(x),Q_y(x))f(x)f(x)^T
 \preceq4\mathbb E_p ff^T=4\mathrm{Id}.
$$
Write $\mathbb E[Z_i\mid Y,\mathcal F_{i-1}]=b+e_i$.
The error is
$$
 e_i=-2a_y\sum_x(Q_y(x)-R(x))_+ f(x)-(1+S(y,y))p_y f(y).
$$
For every unit vector $v$, Cauchy–Schwarz and the divergence
summand bound on $Q_y>R$ give
$$
 \left|2a_y\sum_x(Q_y(x)-R(x))_+\langle v,f(x)\rangle\right|^2
  \le 4a_y^2\mathbb E_{Q_y}\langle v,f\rangle^2
       \sum_{Q_y>R}(Q_y-R)^2/Q_y\le8a_y d_i\le8d_i.
$$
Thus $\|e_i\|^2\le(\sqrt{8d_i}+2\sqrt{p_y})^2\le12(d_i+p_y)$.

Without revealing $Y$ let $n_i=\mathbb E[Z_i\mid\mathcal F_{i-1}]$
and $d'_i$ be the conditional divergence of $(X_i,W_i)$ given
$\mathcal F_{i-1}$ from $p\otimes\mathrm{Fair}$. The second
moment matrix of $Z_i+\mu$ remains bounded by $4\mathrm{Id}$.
Under the reference the mean of $Z_i+\mu$ is $\mu$ and its second
moment matrix is $2\mathrm{Id}$. For any two laws $P,Q$ and scalar
function $F$,
$$
 |\mathbb E_P F-\mathbb E_Q F|^2
 \le 2(\mathbb E_P F^2+\mathbb E_Q F^2)D(P\Vert Q)
$$
by writing the difference of the densities as a difference of
squares, applying Cauchy–Schwarz and using the squared Hellinger
distance $\sum(\sqrt P-\sqrt Q)^2\le D(P\Vert Q)$. Test all unit
directions of $Z_i+\mu$ to get $\|n_i\|^2\le12d'_i$. The chain rule
gives $\mathbb E[\sum_i d'_i\mid U=u]=K_{0u}$.

## Two halves of the sample

Fix the label $u$ and use conditional expectations throughout this
section. Abbreviate $K=K_u$, $K_j=K_{ju}$ for $j=0,1$.
Let $H$ be any positive contraction on the coefficient space, and put
$$
 \Gamma=\mathrm{tr}(H C_u)=\mathbb E\langle b,Hb\rangle,
 \qquad \tau=\mathrm{tr}(H^2),\qquad
 N=\lfloor t/2\rfloor\ge t/3,\qquad h=N^{-1}\sum_{i=1}^N Z_i.
$$
We compare the same vector $Hh$ with and without knowledge of the
winning row. The two estimates are
$$
 \begin{split}
 \mathbb E\langle b,Hh\rangle&\ge\Gamma-\sqrt{12\Gamma K_1/N},\\
 (\mathbb E\|Hh\|^2)^{1/2}&\le\sqrt{12K_0/N}+2\sqrt{\tau/N}.
 \end{split}                                                         \tag{5}
$$
For the first, $\mathbb E\langle Hb,Z_i\rangle=
\mathbb E\langle Hb,b+e_i\rangle$. Use $\mathbb E\|Hb\|^2\le\Gamma$
and Jensen's inequality for the average of the $e_i$. For the
second, $H(Z_i-n_i)$ are martingale differences without revealing
$Y$, of mean squared norm at most $4\tau$ by the second moment
bound on $Z_i+\mu$. Apply orthogonality to their sum, and Jensen
to the average of the $Hn_i$.

For each $N<i\le2N$, the vector $Hh$ is already determined by
$\mathcal F_{i-1}$. Computing $\mathbb E\langle Hh,Z_i\rangle$
with and without the winning row gives
$\mathbb E\langle Hh,b\rangle=\mathbb E\langle Hh,n_i-e_i\rangle$.
Average over these $N$ indices and use the bounds for $e_i,n_i$.
$$
 \mathbb E\langle Hh,b\rangle
 \le(\sqrt{12K_1/N}+\sqrt{12K_0/N})(\mathbb E\|Hh\|^2)^{1/2}
 \le\sqrt{24K/N}(\mathbb E\|Hh\|^2)^{1/2}.
$$
Combining with (5) gives
$$
 \Gamma\le\sqrt{12\Gamma K/N}+17K/N+10\sqrt{\tau K}/N
 \le \Gamma/2+23K/N+10\sqrt{\tau K}/N.
$$
Here $\sqrt{288}<17$ and $2\sqrt{24}<10$. Thus
$t\Gamma\le138K+60\sqrt{\tau K}$.

Finally take $H=tC_u(\mathrm{Id}+tC_u)^{-1}$. Then
$$
 \tau\le T:=t\Gamma=\sum_j\frac{(t\lambda_{uj})^2}{1+t\lambda_{uj}}.
$$
Consequently $T\le138K+60\sqrt{TK}\le1938K+T/2$, so $T\le4000K$.
Average over the label and apply (4) to prove (1).

## All partitions on one induced subtournament

Fix $0<\delta\le1$. Assume $S_n$ and $M\le A_0 n2^n$ for fixed $A_0$. There is an
induced subtournament on $G$, $|G|=\Omega_{A_0}(M)$, such that for
every partition of $G$ into $s$ teams and any approximations to the
sign blocks of real ranks $r_{ij}$ with mean square error at most
$1-\delta$ on $G\times G$ under uniform sampling,
$$
 \left(n+s\sum_{i,j}\frac{|G_i||G_j|}{|G|^2}r_{ij}\right)
 (1+\ln s)\ge c_{A_0,\delta} n^2.                                 \tag{6}
$$
In particular this gives weighted mean rank
$\Omega_{A_0,\delta}(n^2/(s(1+\ln s)))$ for $\ln s=o(n)$.

To prove this take $p$ from (1), with $B\le\ln(2A_0)$.
The positive part of $\ln(Mp_Y)$ has mean at most
$B+1/e$. Thus for some $L$ depending only on $A_0$ the set
$G=\{y:1/4\le Mp_y\le L\}$ has $p$-mass at least $1/2$ and
$|G|\ge M/(2L)$. Write $v_i=|G_i|/|G|$. Discard opponent teams
of mass below $\delta/(4s)$ in the approximation, replacing these
blocks by zero. This increases the overall mean square error by
at most $\delta/4$. Send the row team as label for vertices in $G$,
using an extra label on its complement. For row label $i$ concatenate
the remaining blocks and pad by zeros off $G\times G$, giving rank
at most $\sum_{j:v_j\ge\delta/(4s)}r_{ij}$. Thus the expected rank
under $p$ is at most
$(4Ls/\delta)\sum_{i,j}v_i v_j r_{ij}$.

To transfer the error bound, multiply each approximating entry on $G$
by $a_y a_x$ where $a_y=1/(4Mp_y)\le1$. This cannot increase
the ranks. For $|z|\le1$ and $0\le c\le1$, concavity gives
$$
 1-(z-cb)^2\ge c[1-(z-b)^2]+(1-c)(1-z^2)\ge c[1-(z-b)^2].
$$
Use $c=a_y a_x$ on $G\times G$ and zero elsewhere. The saving relative to
one under $p\otimes p$ is at least
$$
              \frac{|G|^2}{16M^2}\frac{3\delta}{4}
                         \ge\frac{3\delta}{256 L^2}.
$$
Now $I(Y;U)\le\ln(s+1)$, proving (6) by (2).

The theorem and its application are structural. They do not
establish growth of $f(n)/(n2^n)$.

## A limitation of the spectral test

For every sufficiently large $n$ there are doubly regular tournaments with $M$ of order $n2^n$
which fail even $S_3$, yet satisfy (1) with $p$ uniform for
**all** the channels and diagonal choices, using the nominal parameters
$t=n-1$, $m_0=n+1$. Here we test just the conclusion of (1). The
multiplicity assumption and its sampling experiment are unavailable.

Start with $J_1=(0)$ and double by
$$
 J_{2m}=\begin{pmatrix}J_m&J_m+\mathrm{Id}\\
                        J_m-\mathrm{Id}&-J_m\end{pmatrix}.
$$
By induction $J_r$ is skew-symmetric, has signs off the diagonal,
has the first vertex beating all the rest, and satisfies
$J_r J_r^T=(r-1)\mathrm{Id}$. Use
$r=2^{n+\lceil\log_2 n\rceil}=2m$ and delete vertex zero, indexing
from zero, to obtain $M=r-1$ vertices. The restricted sign matrix
has row and column sums zero, by orthogonality with the first row
and skew-symmetry, and its distinct columns have inner product
$-1$. Thus each two vertices have $(M-3)/4$ common predecessors.
The only players beating $m$ are in the lower block. No such player
beats both $1$ and $m+1$, since its two signs sum to at most zero. The triple $1,m,m+1$ can be padded to a list of $t$ targets when $n\ge4$.

For a posterior law $q$ of $Y$ given a label and uniform opponent
weights, split the operator $C$ into the contributions of rows with
$q_y\le M^{-1/2}$ and those of larger mass. The first contribution
has norm at most $4/\sqrt M$, since the ordinary sign matrix even
after changing its diagonal has norm at most $\sqrt M+1$. Its
trace is at most one. The second contribution has trace at most
the total heavy mass $\beta$. By eigenvalue monotonicity and the
increasing, $1$-Lipschitz function $\phi(z)=z^2/(1+z)$ for $z\ge0$,
$$
 \mathrm{tr}\,\phi(tC)\le4t^2/\sqrt M+t\beta.
$$
There are at most $\sqrt M$ heavy rows, so binary data processing
gives $D(q\Vert p)\ge\beta(\ln M)/2-\ln 2$. On averaging over
the label, the spectral sum in (1) is at most
$$
 4t^2/\sqrt M+2t(I(Y;U)+\ln 2)/\ln M.
$$
This suffices for (1) for all large $n$, since the nominal $B$
stays bounded below by a positive constant. The spectral inequality
alone therefore does not force growth of $f(n)/(n2^n)$.

## Finite checks

Run `make spectral` with Python 3.10+ for [the program](spectral.py) and [output](spectral.txt). The code tests the doubling recursion through order 128 before deleting the first vertex. The Paley tournament on seven players gives examples with four label channels and three diagonal conventions. The mask probabilities, matrix inverse and conditional mean identities use exact arithmetic. Divergence calculations and numerical inequalities are floating-point checks separate from the proof.

OpenAI Codex (GPT-6) developed and drafted this argument under the submitter's direction.
