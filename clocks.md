# Prescribing simultaneous winning probabilities

Tony Montero Canete · 27 December 2026 · [Erdős problem 902](https://erdosproblemaday.com/problem/902)

The [earlier strategy note](output/pdf/strategy.pdf) controls every opponent by a single uniform threshold and bounds the entropy deficit. Here we permit a different lower bound on the chance of beating each opponent. We bound the largest atom of the resulting strategy. The argument works for arbitrary set systems.

## A finite criterion

Let $V$ be finite, and let $O_1,\ldots,O_M\subseteq V$. Suppose every subset of at most $t$ points is contained in at least $m$ of these sets, with $m,t$ positive integers. Write $D(b\Vert c)=b\ln(b/c)+(1-b)\ln((1-b)/(1-c))$, with the convention $0\ln 0=0$.

**Theorem.** Fix $0<c<1$ and $c\le b_y\le1$ for each $y\in V$. If $|V|<t$ all points can be covered together. Otherwise let $B$ be the average of the $t$ largest values of $b_y$ and set
$$
 h_*=(tB+1)/(t+1),\qquad
 \kappa=\ln(h_*/c)-tD(B\Vert h_*).
$$
We use $D(1\Vert1)=0$ and $D(z\Vert1)=+\infty$ for $z<1$. If
$$
 \sum_y D(b_y\Vert c)+\kappa\le t\ln(1/c)-\ln(M/m), \tag{1}
$$
then there is a probability vector $q$ such that
$$
 q_i\le 1/m\quad(1\le i\le M),\qquad
 \sum_{i:y\in O_i}q_i\ge b_y\quad(y\in V). \tag{2}
$$

**Proof.** By separation of the compact convex image of the capped probability simplex from the closed orthant $b+[0,\infty)^V$, it suffices to show that for every $w_y\ge0$, some choice of $m$ distinct indices has average $W_i$ at least $L$, where
$$
 W_i=\sum_{y\in O_i} w_y,\qquad L=\sum_y b_yw_y.
$$
Indeed, a normal pointing toward the orthant in a strict separation must have nonnegative coordinates. The uniform law on any such $m$ indices is in the capped simplex. If at most $t$ weights are positive, take indices covering their support.

Otherwise set $v_y(s)=e^{sw_y}-1$ for $s\ge0$ and $Z(s)=\prod_y(1+cv_y(s))$. Draw independent times with distribution functions $cv_y(s)/(1+cv_y(s))$, taking infinite times at zero weights. Let $I$ be the set of the first $t$ arrivals and $S$ the time of the last of those arrivals. Then $0<S<\infty$ almost surely. We claim for every $i$ that
$$
 \mathbb E\left[\mathbf1_{I\subseteq O_i}\exp(S(L-W_i))\right]
 \le c^t\exp\left(\sum_y D(b_y\Vert c)+\kappa\right). \tag{3}
$$

Write $E_k(v_J)$ for the degree-$k$ elementary symmetric function on $J$, including $E_0=1$, and suppress $s$ in $v$. The density of $I\subseteq O_i, S\in ds$ is
$$
 \frac{c^t}{Z(s)}\sum_{y\in O_i}
 \frac{w_y e^{sw_y}}{1+cv_y} E_{t-1}(v_{O_i\setminus\{y\}}).
$$
Indeed for a specified last arrival $y$, its density is $cw_ye^{sw_y}/(1+cv_y)^2$. Each other coordinate contributes its survival probability $1/(1+cv_z)$ multiplied by odds $cv_z$ if it arrived before $y$. Summing over the earlier arrivals gives the stated expression.

For $s>0$ put $h_y=ce^{sw_y}/(1+cv_y)$ and $\Delta=\sum_y D(b_y\Vert h_y)$. Then
$$
 e^{sL}/Z(s)=\exp\left(\sum_y D(b_y\Vert c)-\Delta\right).
$$
Compare to independent exponential clocks on $O_i$ with rates $w_y$, ignoring zero rates. Their density for a specified set $J\subseteq O_i$ of the first $t$ arrivals with $t$-th time $s$ is
$$
 e^{-sW_i}\left(\prod_{z\in J}v_z\right)\sum_{y\in J}\frac{w_y}{v_y},
$$
where $|J|=t$ and all its weights are positive. This follows by the same calculation at $c=1$ restricted to $O_i$. In particular the factor $e^{sw_y}$ cancels with $1+v_y$ at the last arrival.

In the density for the original clocks keep just the terms with $I=J$, and multiply by $e^{s(L-W_i)}$. Its ratio to this exponential-clock density is
$$
 c^t\exp\left(\sum_y D(b_y\Vert c)-\Delta\right)
 \frac{\sum_{y\in J}(w_y/v_y)(h_y/c)}{\sum_{y\in J} w_y/v_y}.
$$
The weighted mean is at most the ordinary mean $\bar h/c$ on $J$, because $w/(e^{sw}-1)$ decreases in positive $w$ while $h$ increases. This follows also by averaging the products of pairwise differences. With $\bar b$ the mean on $J$, the log-sum inequality gives $\Delta\ge tD(\bar b\Vert\bar h)$. Thus the remaining multiplier after taking out $c^t\exp(\sum_yD(b_y\Vert c))$ is at most
$$
 \max_{0<x\le1} (x/c)e^{-tD(\bar b\Vert x)}\le e^{\kappa}.
$$
Indeed for a mean $z$ the maximum is at $x=(tz+1)/(t+1)$ by differentiation. Its log is increasing in $z$ since the derivative at $0<z<1$ is $t\ln(x(1-z)/(z(1-x)))>0$, and $\bar b\le B$. Use continuity at one. Summing over $J$ and integrating proves (3), since the comparison density has total mass at most one.

For each possible $I$ take a fixed list $J(I)$ of $m$ distinct indices covering it. By (3) and (1),
$$
 \mathbb E\left[\frac1m\sum_{i\in J(I)}e^{S(L-W_i)}\right]
 \le (M/m)c^t\exp\left(\sum_y D(b_y\Vert c)+\kappa\right)\le1.
$$
If every possible list had average $W_i$ strictly below $L$, the random average of exponentials would be strictly greater than one almost surely by Jensen and $S>0$. This gives the required contradiction. Separation now produces one law satisfying all constraints simultaneously. $\square$

The loss $\kappa$ is nonnegative by testing $x=B$ in the maximum, and is at most $\ln(1/c)$. In fact
$$
 \kappa\le\frac{B-c+1/(t+1)}c\le
 \frac{1}{c}\left(\sqrt{\frac{\sum_yD(b_y\Vert c)}{2t}}+\frac{1}{t+1}\right)
$$
by $\ln z\le z-1$, Pinsker and Cauchy-Schwarz. Thus it tends to zero when $c$ is bounded below, $t\to\infty$ and the divergence sum is $o(t)$.

Some loss is necessary in the general finite statement. For $V$ of size $t+1$, take all $t+1$ sets missing exactly one point, and $m=1$. At $c=2/5$ and constant $b_y=t/(t+1)$ the slack in (1) **with the loss omitted** is $t\ln(1+1/t)+\ln(1-c)\ge\ln(6/5)>0$. Increasing all $b_y$ slightly would still meet that weaker condition, but the left sides of the winning constraints in (2) sum to exactly $t$. This rules out simply dropping the loss.

## Application to tournaments

In a tournament of order $M\ge n$ with $S_n$, take $O_i$ to be the opponents beaten by $i$. For $1\le t<n$ we can use $m=(n+1)2^{n-1-t}$. Indeed if $n-1$ targets have at most $n$ common predecessors, a single additional target beating all those predecessors exists by padding to size $n$. This leaves no common predecessor. At earlier stages one can append a vertex of largest outdegree in the tournament of remaining predecessors and at most halve their number. At $t=n$ use $m=1$.

For $M=2^n n^{O(1)}$, $0<\alpha<1$ fixed and $t=\lfloor\alpha n\rfloor$, any prescribed profile with
$$
 \sum_y D(b_y\Vert c)\le n(\alpha\ln(1/(2c))-\eta)
$$
for fixed $0<c<1/2$, $\eta>0$, is feasible for large $n$, with $\max_i q_i\le 2^{-(1-\alpha)n+O(\ln n)}$. For example, take $\alpha=1/2$ and $c=2/5$. One may require winning probability at least $3/5$ against every member of any designated set of $n$ opponents and at least $2/5$ against everyone else, since $(3/2)^2<(5/4)^5$.

By antisymmetry, $\sum_y q_y(b_y-c)\le 1/2-c-\|q\|_2^2/2$. For any subset $U$, taking $r$ independent targets from $q$ leaves at most $\sum_{y\in U}(1-b_y)^r$ common predecessors in $U$ in expectation. Indeed a row surviving a single draw must have beaten the target and hence was not beaten by it.

## Nearly balanced strategies at all polynomial factors

For an $S_n$ tournament put $C_n=M/(n2^n)$, with $M=2^n n^{O(1)}$, and $\gamma=0.7766$. Fix $0<\alpha\le1$. Use $t=\lfloor\alpha n\rfloor$ if $\alpha<1$, and $t=n-\lceil\sqrt n\rceil$ if $\alpha=1$. We may take the actual minimum number $m$ of common predecessors at depth $t$, with
$$
 m\ge(\gamma-o(1))n2^{n-t}.
$$
Indeed for any fixed $j\ge7$ the [earlier bounds](tilt.tex) give at least $((98.9048+1/2)2^{j-7}-1/2-o(1))n$ predecessors of any $n-j$ targets, by the depth-seven estimate and the recursion $X_i\ge2X_{i-1}+1/2$. In the bipartite copy use targets on the first side with $a_i\to b_i$ on the diagonal, so their predecessors on the second side are exactly the original ones. The preliminary size reduction in that proof serves to deduce $\ln M_j=(\ln2+o(1))n$ on both sides, already true here. Double backwards to $t$, take a liminf and then let $j$ grow, using $99.4048/128=0.7766$.

For any probability weights $w_y$ with $n^2\sum_y w_y^2=O(\ln n)$ and $n\max_y w_y=o(1/\ln n)$, there is a strategy $q$ with atoms at most $1/m$ such that for independent $X\sim q,Y\sim w$,
$$
 \Pr(X\to Y)\ge\frac12+\frac{\alpha n}{4}\sum_y w_y^2-
 \frac{\ln(C_n/\gamma)+o(1)}{2\alpha n}.
$$
To see this fix $\eta>0$ and choose
$$
 a_n=\frac{\alpha^2 n^2\sum_y w_y^2/2+\ln(C_n/\gamma)+\eta}{2\alpha},\qquad
 c=1/2-a_n/n,\qquad b_y=c+\alpha n w_y/2.
$$
Here $a_n=O(\ln n)$ and $C_n\ge\gamma-o(1)$. Taylor expansion about $c$ gives $\sum_yD(b_y\Vert c)=\alpha^2 n^2\sum_yw_y^2/2+o(1)$, since the total cubic error is $O(n\max_y w_y\cdot n^2\sum_y w_y^2)=o(1)$ and replacing $1/(2c(1-c))$ by $2$ costs $o(1)$ in total. Also $t\ln(1/(2c))=2\alpha a_n+o(1)$ and $\kappa=o(1)$. Thus (1) holds for large $n$ with slack at least $\eta/2$. Average the constraints of (2) using $w$ and let $\eta\downarrow0$ by diagonalization.

## A limitation of optimizing a single group

For $t=n$, set $b_y=b$ on $Bn+o(n)$ opponents and $b_y=c$ elsewhere, with $B>1$ and $1/B<b<1$. The leading slack per $n$ in (1) is $\ln(1/(2c))-BD(b\Vert c)$ when $M=2^n n^{O(1)}$. Its maximum over $0<c<b$ occurs at $c=(Bb-1)/(B-1)$ by differentiation. Substitution gives $F(B)-F(Bb)-\ln2$, where $F(x)=x\ln x-(x-1)\ln(x-1)$. This recovers the elementary counting threshold in that group while also guaranteeing an exterior margin. It leaves the order of growth in problem 902 open.

OpenAI Codex (GPT-6) developed this proof under the submitter's direction.
