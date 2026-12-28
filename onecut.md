# A one-step counting cutoff for fixed order ratios

Tony Montero Canete · 28 December 2026 · [Erdős problem 902](https://erdosproblemaday.com/problem/902)

This refines [the multiplicity argument](spread.md) at fixed $C$. Suppose $M=(C+o(1))n2^n$ and $2C>1$, with $F(2C)>\ln 2$, where $F(a)=a\ln a-(a-1)\ln(a-1)$ for $a\ge1$ and $F(1)=0$. This last inequality holds throughout the possible range given the lower bounds of the project. Let $\kappa(C)$ be the unique root in $(0,2C-1)$ of
$$
 F(2C)-F(2C-\kappa(C))=\ln 2 .
$$
For each fixed $\delta>0$ there is $c(C,\delta)>0$ with the following property. For every $S_n$ tournament at this order and every $B$ of size at most $cM$, at least
$$
 \binom Mn\exp(-O_{C,\delta}(n))
$$
of the $n$-sets $T$ satisfy $D(T)\cap B=\varnothing$ and $|D(T)|<(\kappa(C)+\delta)n$. In particular the cutoff coefficient can be taken below $C-1/4$. For $C=1$ the root is $0.7061846266\ldots$.

The proof uses the same $n-1$ initial targets as in [spread.md](spread.md). Decrease $\delta$ if necessary to have $k=\kappa(C)+\delta<2C-1$. Take $0<\eta<1$ so small that
$$
 \int_0^1 g(k/(2C+\eta-u))\,du>\ln 2,
 \qquad g(t)=-\ln(1-t).
$$
This is possible since at $\eta=0$ the integral is $F(2C)-F(2C-k)$. Give the players of $B$ extra weight $2C$. For $c$ small enough the nominal total weight after $n-1$ halvings is at most $(2C+\eta/2)n$ for all large $n$. As in (4)–(6) of the multiplicity proof there are $M^{n-1}\exp(-O_{C,\delta}(n))$ lists of $n-1$ targets whose predecessors $R$ have total weight at most $(2C+\eta)n$. For each of these put $z=|R\cap B|/n$, $x=|R|/n$, so $1\le x\le2C(1-z)+\eta$ and $z<1$.

If it is impossible to extend this list as desired, draw an $n$-set $U$ in $R$ including $B\cap R$ and sampling the other $l=n(1-z)$ players uniformly. For any player $y$ with positive probability $w_y$ to beat all of $U$, equation (7) of the multiplicity proof before Jensen reads
$$
 -\frac1n\ln w_y\ge\frac1n\sum_{j=0}^{l-1}g\left(\frac{k}{x-z-j/n}\right)
 \ge \frac1l\sum_{j=0}^{l-1}g\left(\frac{k}{2C+\eta-j/l}\right).
$$
Indeed $x-z\le (1-z)(2C+\eta)$ since $\eta<1$, and $g$ is convex with $g(0)=0$. Also $l\ge n(1-\eta)/(2C)$, so these Riemann sums converge uniformly to the integral above. For large $n$, $\sum_y w_y<1$, contradicting $S_n$. Complete the lists and pad as in the main proof.

Finally $\kappa(C)<C-1/4$. When $C\le 3/4$ this follows from $\kappa(C)<2C-1$. Otherwise the function $u\mapsto g((C-1/4)/(2C-u))$ is strictly convex on $[0,1]$ and its value at $1/2$ is $\ln 2$, so its integral exceeds $\ln 2$.

For the scalar counting inequality with one required predecessor, the cutoff cannot be reduced by a fixed positive amount. Indeed, take $m=\lfloor2Cn\rfloor$, $z=0$ and $0<k<\kappa(C)$. Stirling's formula gives
$$
 \frac1n\ln\left(M\frac{\binom{m-\lceil kn\rceil}{n}}{\binom mn}\right)
 \longrightarrow \ln 2-F(2C)+F(2C-k)>0 .
$$
Thus the scalar upper estimate for the sum of the winning probabilities is exponentially large in this case. This makes no claim that a tournament attains that estimate. Sharpness for minimum tournaments is open.

OpenAI Codex (GPT-6) developed and drafted this argument under the submitter's direction.
