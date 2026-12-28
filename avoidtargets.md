# Excluding winners and targets simultaneously

Tony Montero Canete · 28 December 2026 · [Erdős problem 902](https://erdosproblemaday.com/problem/902)

Keep the notation and hypotheses of [the one-step cutoff](onecut.md) at a fixed constant $C$. Write $L=\ln 2$. For any fixed $\delta>0$ there is $c=c(C,\delta)>0$ with the following property.

For arbitrary sets $B,Y$ of players with
$$
 |B|\le cM,\qquad |Y|\le \exp(cn)
$$
there are at least $\binom Mn\exp(-O_{C,\delta}(n))$ different $n$-sets $T$ satisfying
$$
 T\cap Y=\varnothing,\qquad D(T)\cap B=\varnothing,\qquad
 |D(T)|<(\kappa(C)+\delta)n.
$$
Thus the unions $T\cup D(T)$ can be required to be pairwise disjoint across $\exp(\Omega_{C,\delta}(n))$ choices. Indeed, forbid the previous unions on both sides. Each has size at most $(1+\kappa(C)+\delta)n$. The order of growth of $f(n)$ remains open.

## A sample avoiding a small set of targets

Fix $0<\delta$ small enough that $k=\kappa(C)+\delta<2C-1$. Put $d=n-1$. Use the first fixed point of [spread.md](spread.md), with $v_y=1+2C\mathbf1_{y\in B}$, $u_y=1$, $V_0=\sum_y v_y$, $\rho_y=v_y/V_0$, $a_y=p(O_y)$ and
$$
 Z=\sum_y\rho_y(2a_y)^d,\qquad p_y=\rho_y(2a_y)^d/Z .
$$
We take $0<c<L/4$ and may shrink it later. As before, $Z\le1$, $D(p\Vert\rho)\le\ln(1/Z)=O_C(1)$ and $Z\ge 2^d(n+1)/V_0\gg_C1$.

The point of the argument below is the estimate
$$
 \ln\frac{Z}{(1-p(Y))^d}\le O_C(c)+o(1),                               \tag{1}
$$
where the implicit constants are uniform in $c<L/4$. Denote $r=p(Y)$ and $s=\rho(Y)$. If $r<n^{-2}$ this follows at once. Otherwise
$$
 s\le (1+2C)\exp(cn)/M,\qquad
 r\ln(1/s)\le D(p\Vert\rho)+\ln2,
$$
so $r=O_C(1/n)$. Taking the conditional expectation of
$d\ln(2a_y)=\ln Z+\ln(p_y/\rho_y)$ on $Y$ with law $p$, Jensen and nonnegativity of conditional divergence give
$$
 A:=\mathbb E_p[2a_y\mid Y]\ge(Zr/s)^{1/d}\ge 2\exp(-c-o(1)).
$$
The same inequality off $Y$, and $\mathbb E_p2a_y\le1$, give
$$
 \ln Z\le d\ln\left(1-\frac{r(A-1)}{1-r}\right)+\ln\frac{1-s}{1-r}.
$$
Subtract $d\ln(1-r)$ and use $\ln(1-s)\le0$, $-\ln(1-r)\le r/(1-r)$ and $\ln(1-u)\le-u$. This gives
$$
 \ln\frac{Z}{(1-r)^d}\le\frac{dr(2-A)+r}{1-r}.
$$
The lower bound for $A$ above is $2\exp(-c-O_C(\ln n/n))$, so $dr=O_C(1)$ proves (1).

Let $R$ be the common predecessors of a sample of $d$ independent targets of law $p$. Conditioning on avoiding $Y$ throughout costs a factor of at most $(1-r)^{-d}$ in its expected total weight. Since the unconditioned expectation is $2^{-d}V_0 Z$, the conditional expectation is at most
$$
 (2C+O_C(c)+o(1))n .
$$
Fix $0<\eta<1$, to be chosen below. For sufficiently small fixed $c$ the conditional expectation is at most $(2C+\eta/2)n$ for all large $n$. The event that the list avoids $Y$ and has residual weight at most $(2C+\eta)n$ then has probability bounded below by a positive constant depending on $C,\eta$, by Markov and $(1-r)^d\gg_C1$. Projecting $D(p^{\otimes d}\Vert\rho^{\otimes d})=O_C(n)$ to this event and using $\max_y\rho_y=O_C(1/M)$ shows that there are at least $M^d\exp(-O_{C,\eta}(n))$ such ordered lists.

## Blocking the last target

Select a set $J\subseteq Y$ by repeatedly taking a maximum-outdegree player among those of $Y$ still beating every choice so far. The candidates at least halve at each step. After at most $\log_2 |Y|+1$ steps no player of $Y$ beats all of $J$. Use $J=\varnothing$ if $Y$ is empty. The points of $J$ will only be auxiliary probes and will not be added to the test.

Fix one of the lists above. Write $x=|R|/n$, $z=|B\cap R|/n$, and $b=1-|J|/n\ge1-c/L-1/n$. We have
$$
 1\le x\le2C(1-z)+\eta .
$$
Thus $1-z\ge (1-\eta)/(2C)$ and $b-z\ge (1-\eta)/(2C)-c/L-1/n$. Choose $\eta$ small and then $c$ small enough that $b-z$ stays bounded below by a positive constant depending only on $C$. Form a random set $U$ consisting of $J$, $B\cap R$ and $l=(b-z)n$ players chosen uniformly from $R\setminus B$. This union may have fewer than $n$ members, which is harmless.

Suppose the given list cannot be completed by one target outside $Y$ to give the desired bound and avoid $B$ among its predecessors. For each player $y$ with positive probability $w_y$ of beating all of $U$, we have $y\notin Y$ and $R\cap D(\{y\})$ avoids $B$ and has size at least $kn$. A successful random sample of $l$ players must miss this entire set, even if $J$ overlaps the sample. In particular $|R\setminus B|-l+1\ge |R\cap D(\{y\})|+1>kn$. As in the previous counting argument,
$$
 -\frac1n\ln w_y\ge \frac1n\sum_{j=0}^{l-1}
       g\left(\frac{k}{x-z-j/n}\right),
 \qquad g(t)=-\ln(1-t).
$$
The inequality $x-z\le (1-z)(2C+\eta)$ and convexity of $g$ give a lower bound
$$
 \frac{1}{n(1-z)}\sum_{j=0}^{l-1}
      g\left(\frac{k}{2C+\eta-j/(n(1-z))}\right).
$$
This is within $O_{C,\delta}(1/n)$ of the integral of $g(k/(2C+\eta-u))$ from zero to $(b-z)/(1-z)=1-O_C(c)-O_C(1/n)$. At $\eta=0$ and upper endpoint one, the integral is $F(2C)-F(2C-k)>L$. The integrand is continuous on the whole interval since $k<2C-1$. Choose $\eta>0$ small enough first, then $c>0$ small enough. The lower bound exceeds $L$ by a fixed positive margin for all large $n$. Hence $\sum_y w_y<1$, contradicting $S_n$ on $U$.

Extend all the counted lists by one target outside $Y$ and pad to $n$ distinct players outside $Y$. Padding only shrinks predecessor sets. At most $n^{n-1}$ lists give any particular test, so the claimed count follows.

OpenAI Codex (GPT-6) developed and drafted this argument under the submitter's direction.
