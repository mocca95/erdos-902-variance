# Local assignments and simultaneous replacement lists

Tony Montero Canete · 28 December 2026 · [Erdős problem 902](https://erdosproblemaday.com/problem/902)

These results describe a limitation of assigning each row to one coordinate before changing several columns. They do not prove a stronger lower bound for the minimum order.

Let $T$ be an $S_n$ tournament of order $M\le n^2 2^n$. Write $D(Y)$ for the players beating every target in a list $Y$. Let $B$ meet every $D(Y)$ for $|Y|=j$, where $j\asymp n$, $j\le n$. Write $m=|B|=bn2^j$. The transversal need not be minimum. Every $B\cap D(P)$ for $|P|=j-a$ is itself a level-$a$ transversal, by padding repeated targets. Thus
$$
 |B\cap D(P)|\ge(n+1)2^{a-1}\qquad(1\le a\le j).             \tag{1}
$$
Indeed, $n$ or fewer rows are all beaten by one player and cannot work at level one. At any higher level, taking the target of largest outdegree within a transversal at least halves its size while dropping the level by one. In particular $b>1/2$.

Use a base list $Y$ of $J=j-1$ targets. The spare position ensures every modified list still has more than $n$ witnesses in $B$. Each row $x\in B$ receives an owner $c(x)\in[J]$. For $S\subset[J]$ write
$$
 R_S=B\cap D(Y_{[J]\setminus S}).
$$
A family of nonempty sets $F_i\subset V(T)$ of alternative targets **works on** $S$ if replacing $Y_i$ by any $z_i\in F_i$, independently for $i\in S$, leaves no surviving row $x$ with $c(x)\in S$. The targets outside $S$ stay fixed. Whenever the requests have at most $n$ rows each, this can be done by requiring $z_i$ to beat every row in $R_S$ owned by $i$. Whether the same alternatives work on many different $S$ is a different issue.

Take $Y_i$ independently from a law against which every row wins with probability at most $1/2$. Such a law follows by minimax for the skew sign matrix. Independently give the rows independent uniform owners. All proportions of $S$ below refer to uniform $k$-subsets of $[J]$.

## A gap for the number of guaranteed rows

Suppose $k\to\infty$ and $2^k b=o(j)$. Put $r=k-1$ and $h=\lfloor r/2-r^{2/3}\rfloor$. With probability tending to one the following hold.

* For a proportion $1-o(1)$ of the $S$, there are sets $F_i(S)$ for $i\in S$ working on $S$, each obtained by asking the target to beat $o(n)$ specified players. Each has at least $2^{n-o(n)}$ members.
* Say a target blocks a row if the row does not beat the target, including equality. For any **one** family $(F_i)$, let $Z$ be the set of rows blocked by every member of some $F_i$. If this family works on a proportion $\eta$ of the $S$, then
$$
 |Z|\ \ge\ (\eta-o(1))\,n2^r\frac{\binom Jh}{\binom rh}.                \tag{2}
$$
The error is uniform over the families, including those chosen after seeing $Y$ and the coloring. The factor after the parentheses grows faster than every power of $n$, since $r=O(\ln n)$ and $h\to\infty$.

For the first part, $\mathbb E |R_S|\le 2^{k+1}bn$. More generally, if $\ln j=o(t)$ and $2^k bn/j=o(t)$, the requests can be limited to $t$ rows. Indeed, for a random $S$ the probability of $|R_S|>Jt/2$ tends to zero by Markov's inequality. Otherwise, conditional on $S,Y$, the probability any owner has more than $t$ rows in $R_S$ is at most $J\exp(-c t)$ for an absolute $c>0$ by the binomial tail. Average over $S$ and use Markov again. When $t=o(n)$ the number of targets beating every row of each request is at least $(n+1)2^{n-t-1}$ by (1) with $B=V$, $j=n$. The assumptions permit such a $t$.

For the second part choose a uniform $r$-set $A$. By (1), $|R_A|\ge n2^r$. Write $H_x=\{i:x\text{ does not beat }Y_i\}$, so $R_A=\{x:H_x\subseteq A\}$. Conditional on $A,Y_{A^c}$, for each $x\in R_A$ the size of $H_x$ stochastically dominates a binomial variable with parameters $r,1/2$. Write $P_A$ for the fraction of rows of $R_A$ with $|H_x|<h$. Its conditional expectation is at most $e^{-2r^{1/3}}$ by Hoeffding. Also put
$$
 L_A=\sum_{i=1}^J\left|\frac{|\{x\in R_A:c(x)=i\}|}{|R_A|}-\frac1J\right|.
$$
The conditional expectation of $L_A$ given $A,Y$ is at most $\sqrt{J/|R_A|}$ by the binomial variance and Cauchy–Schwarz. Consequently with high probability over $Y,c$,
$$
 \mathbb E_A\big[L_A+P_A\big]=o(1).
$$
Fix such $Y,c$. For **any** $Z\subseteq B$, each $x\in Z$ with $|H_x|\ge h$ lies in $R_A$ only if $A$ contains at least $h$ particular positions where it failed to beat the base target. Hence
$$
 \mathbb E_A\frac{|Z\cap R_A|}{|R_A|}\le o(1)+\frac{|Z|}{n2^r}\frac{\binom rh}{\binom Jh}.
$$
For each $i\notin A$ with $A\cup\{i\}$ working, every row of $R_A$ owned by $i$ must be in $Z$. Otherwise choose in each of the $r+1$ sets an alternative beaten by that row. By the definition of $L_A$, the fraction of such indices among all $J$ is at most $L_A+|Z\cap R_A|/|R_A|$. Its average equals $(1-r/J)\eta$. This proves (2).

## A gap even when requests can force extra rows automatically

A menu defined by $t$ requests can block many more than $t$ rows. The next assertion concerns the requests themselves. Suppose
$$
 k\to\infty,\qquad b k=o(2^k),\qquad 2^k b k=o(j).
                                                               \tag{3}
$$
For instance take $k=\lfloor(\log_2 j)/2\rfloor$ when $b=o(\sqrt{j}/\ln j)$. Choose an integer $t$ with $\ln j+2^k bn/j=o(t)$ and $t=o(n/k)$. With high probability the separate solutions above exist with at most $t$ requests each. **Every common choice of request lists $T_i$ of length at most $t$, with $F_i=D(T_i)$, works on only $o(1)$ of the $S$.** The lists can use players outside $B$ and may depend on $Y,c$.

### A law on the possible answers

For each list $T$ of at most $t$ players there is a law $q$ supported on $D(T)$ such that with $u$ uniform on all players and $B_0=t\ln2+\ln(2n)$,
$$
 D_{\rm KL}(q\Vert u)\le B_0,\qquad
 q(\{y:x\text{ beats }y\})\le \tfrac12+B_0/(2s)\quad(x\in V),\qquad s=\lfloor n/2\rfloor .         \tag{4}
$$
Indeed for any probability law $w$ on the vertices let $a_y$ be the $w$-mass beaten by $y$. Append $s$ independent targets of law $w$ to $T$. By (1) on the full vertex set and $M\le n^22^n$,
$$
 \mathbb E_{y\sim u}\mathbf1_{y\in D(T)}e^{2s(a_y-1/2)}\ge
 \mathbb E_{y\sim u}\mathbf1_{y\in D(T)}(2a_y)^s\ge e^{-B_0}.
$$
Taking logarithms and using the finite Gibbs variational identity, then convex minimax over $q$ supported on $D(T)$ and $w$, gives one $q$ such that
$$
 D_{\rm KL}(q\Vert u)+2s(1/2-\mathbb E_q a_y)\le B_0
$$
for every $w$. Setting $w=q$ proves the entropy bound by antisymmetry, and the point masses give the marginal bounds. The Gibbs identity follows by subtracting the divergence from the normalized exponential weights.

### The masks with at most one failure

The expected value of
$$
 W(Y)=\mathbb E_S |\{x\in R_S:|H_x|\le1\}|
$$
is at most $2bn(1+2k)$, by the all-win event and a union bound over the one permitted failure inside $S$. Thus with high probability $2^{-k}W(Y)=o(n)$ by (3). Fix any such $Y$. For any lists $T_i$ draw the $z_i$ independently from the laws (4). For a random $S$ the expected number of surviving rows with at most one failure in $Y$ is at most
$$
 (1/2+B_0/(2s))^k W(Y)=o(n).
$$
Here $kB_0/n=o(1)$. By (1), each modified list leaves at least $n+1$ rows. Thus with probability $1-o(1)$ over $z$, all but $o(1)$ of the $S$ have at least $n/2$ survivors with $|H_x|\ge2$. The error bounds hold uniformly in the lists.

### A bound using the independent owners

Fix $Y,z$ independently of the owners. For each $S$ let $G_S$ be the surviving rows with $|H_x|\ge2$. Let $X_S=1$ if $|G_S|\ge n/2$ and no member of $G_S$ has owner in $S$, and set $X_S=0$ otherwise. Then
$$
 \mathbb E_c X_S\le p=e^{-nk/(2J)}.
$$
Each color variable can affect at most $d=\binom{J-2}{k-2}$ indicators, since $S$ must contain two specified positions in $H_x$. With $N=\binom Jk$, for every $\theta>0$,
$$
 \mathbb E_c\exp\Big(\frac\theta d\sum_S X_S\Big)
 \le\prod_S(\mathbb E_c e^{\theta X_S})^{1/d}
 \le(1+p(e^\theta-1))^{N/d} .
$$
The first inequality follows by integrating the colors one at a time and using Hölder with exponent $d$ on the at most $d$ factors depending on each color, padding with constants. Take $\theta=nk/(4J)$. For any fixed $\epsilon>0$, the probability that $\sum X_S\ge\epsilon N$ is at most $\exp(-\Omega_\epsilon(nJ/k))$, since $N/d=J(J-1)/(k(k-1))$.

Now average over the uniform product law $u^J$ for $z$ and use Markov. With probability tending to one over $c$ the event $E=\{z:\sum X_S\ge\epsilon N\}$ has $u^J$-mass at most $\exp(-\Omega_\epsilon(nJ/k))$. This one event is defined without using any request lists. For any choices of those lists, the product law $Q=\bigotimes_i q_i$ in (4) has
$$
 D_{\rm KL}(Q\Vert u^J)\le J B_0=o(nJ/k),\quad
 Q(E)\ln(1/u^J(E))\le D_{\rm KL}(Q\Vert u^J)+\ln2 .
$$
The second inequality follows by projecting to the event, and $Q(E)=0$ if $u^J(E)=0$. Thus $Q(E)=o(1)$ uniformly, even for lists chosen after the colors. If at least $2\epsilon N$ of the $S$ worked, the result on masks with at most one failure would give $Q(E)=1-o(1)$. This contradiction for each fixed $\epsilon$ proves the assertion.

## Fixed requests almost as long as the original test

There is another regime where we can use longer common requests. Put $k=\lfloor(\log_2 j)/2\rfloor$ and let $\epsilon>0$ be fixed. Assume $\ln(2b)=o((\ln n)^{\epsilon/(1+\epsilon)})$. For sufficiently large $n$ put
$$
 t=\left\lfloor n-\frac{(1+\epsilon)n}{\log_2\ln n}\right\rfloor .
$$
With high probability the separate solutions exist with $o(n)$ requests each for $1-o(1)$ of the $S$, whereas every common choice with at most $t$ requests per position works on only $o(1)$ of the $S$. For any fixed $0<\delta<1$ and $t=\lfloor(1-\delta)n\rfloor$ the same conclusion holds under the weaker hypothesis $b=j^{o(1)}$.

In fact the first assertion was proved above. For the second, in the moment bound preceding (4) take $s=n-t-1$. For any $w$ some $y\in D(T)$ has $a_y\ge \tfrac12\exp(-B_0/s)$. By minimax there is a law on $D(T)$ against which every row wins with probability at most $\rho=1-\tfrac12\exp(-B_0/s)$. For this $t$ the quantity $1-\rho$ is of order $(\ln n)^{-1/(1+\epsilon)}$. Thus we have the following consequence of the hypothesis
$$
 bk^2 \rho^k=o(1).
$$
For the more general $b=j^{o(1)}$, take instead a fixed $t=\lfloor(1-\delta)n\rfloor$ for any fixed $0<\delta<1$, when the condition is automatic. For the displayed almost-full $t$ we assume $\ln(2b)=o((\ln n)^{\epsilon/(1+\epsilon)})$.

Replace the cutoff of one failure by two. The expected number of rows in $R_S$ with at most two failures is at most
$$
 2bn\left(1+2k+4\binom{k}{2}\right)
$$
by the same union bound. Multiplication by $\rho^k$ gives $o(n)$. As before, with high probability in the base list, for any request lists one can find a vector $z$ of replies leaving at least $n/2$ surviving rows with at least three failures for all but $o(1)$ of the $S$. The error is uniform because the bound on the expected number of exceptional rows uses only $Y$ and the same $\rho$ for every list.

Use these surviving rows in $X_S$. Each owner now affects at most $\binom{J-3}{k-3}$ indicators. With the same exponential parameter as before, the tail for a fixed positive proportion is at most $\exp(-\Omega(nJ^2/k^2))$. This allows a union bound over all $M^J=\exp(O(nJ))$ vectors $z$. Therefore a positive fixed proportion cannot work, proving the assertion.

The obstruction concerns independent answer sets fixed across different choices of $S$. It allows a coordinated choice of a full tuple, or a protocol in which the requests change as the other answers change. In particular no contradiction with the initial $S_n$ hypothesis has been obtained.

OpenAI Codex (GPT-6) developed and drafted this argument under the submitter's direction.
