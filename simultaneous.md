# A local lemma for simultaneous reversals in Schütte tournaments

Tony Montero Canete · 27 December 2026 · [Erdős problem 902](https://erdosproblemaday.com/problem/902)

Write $D(Y)$ for the vertices beating all members of $Y$. Let $f(n)$ be the minimum order, among tournaments of order at least $n$, at which every $n$-set $Y$ has $D(Y)\ne\varnothing$. Put $L=\ln 2$. All logarithms are natural.

**Theorem.** For all sufficiently large $n$,
$$
 2^{-n}f(n)\ \le\ L n^2+n\ln n+(1+\ln L-2L)n+
 (1/L-3/2)\ln n+O(1).                                      \tag{1}
$$

The saving over the first moment is $(2Ln+\ln n+O(1))2^n$. In particular the coefficient of $\ln n$ in (1) is negative. The order of growth is still open. In [the list argument](repair.md) our repair rule protected all the original winners of any set that might lose all its winners. Here we only require one original winner to survive at each covered set.

Write
$$
 p=2^{-n},\qquad \lambda=Mp,\qquad A=\binom Mn,\qquad B=Ae^{-\lambda}.
$$
Take $M$ equal to the ceiling of $2^n$ times the right hand side of (1) with a fixed, sufficiently large positive constant $a$ in place of $O(1)$. Put $d=1+\ln L-2L$. As in [the list argument](repair.md), Stirling's formula gives
$$
 \ln A=Ln^2+n\ln n+(1+\ln L)n+(1/L-1/2)\ln n
       +d/L-\tfrac12\ln(2\pi)+o(1).
$$
Thus $p^2 B/n\to e^{d/L-a}/\sqrt{2\pi}$. We can and do impose
$$
 Bp^2\le \alpha n
$$
for an arbitrarily small fixed $\alpha>0$, by increasing $a$. The estimate on the saving follows by taking $d+2L$ in place of $d$ and $1/L-1/2$ as the coefficient of $\ln n$ to make the logarithm of the first moment bounded, as detailed in the list argument.

## Counts in the initial tournament

All tests are $n$-sets. A test $W$ is uncovered if $D(W)=\varnothing$. For each such $W$, a candidate is $x\notin W$ with exactly one loss to $W$. Write $y=y(W,x)$ for the member of $W$ beating $x$. Option $(W,x)$ reverses $y\to x$. Let $N(W)$ be the candidates.

For a covered $Y$, an option $(W,x)$ attacks a winner of $Y$ if $x\in Y$ and $y(W,x)\in D(Y)$. Define

* $H(Y)$ to be the number of attacking options, counting each pair $(W,x)$ once.
* $J_s(W)$ to be the number of pairs $(x,Y)$ such that $(W,x)$ attacks a winner of $Y$ and $|D(Y)|=s$.
* $F(y,x)$ to be the number of uncovered $W$ for which option $(W,x)$ reverses $y\to x$.

Also let $G(y,x)$ count all uncovered $V$ containing $x$ with $y\in N(V)$.

Set
$$
 k=\lceil n^2/1000\rceil,\quad
 g_0=1,\quad g_j=(e\lambda/j)^j\quad(j\ge1).
$$
We will prove that for any sufficiently small fixed $\eta>0$, taking $\alpha$ sufficiently small in terms of $\eta$, the following hold simultaneously with high probability in a fair tournament.

1. For every uncovered $W$, $n^3/4\le |N(W)|\le 2n^3$. For every arc, $F(y,x)\le 10n/\ln n$ and $G(y,x)\le 10n$.
2. For every covered $Y$ with $s=|D(Y)|\le n$, $H(Y)\le\eta ns$.
3. For every uncovered $W$ and $1\le s<k$, $J_s(W)\le\eta n^3 g_{s-1}$.

## Why these counts suffice

Choose a candidate independently and uniformly at each uncovered test and perform the union of the chosen reversals. Forbid the following elementary events, each prescribing the choices at $j$ distinct uncovered tests. Give it weight $(8/n^3)^j$, at least $2^j$ times its probability.

* A chosen candidate $x$ for $W$ loses a previously held win $x\to z$ against $z\in W$ because of a choice at some other uncovered test. Specify the two choices.
* For a covered $Y$ specify one option attacking each of its $s$ winners, with all $s$ options at distinct uncovered tests. Forbid their joint selection.

Avoidance suffices. Every new winner then remains a winner, and if a covered test lost all original winners we could name one chosen option per lost winner. Those options would be at distinct tests since a reversal removes a win from only one player.

At each uncovered test $W$, the total weight of events of the first kind using its variable is $o(1)$. When $W$ supplies the harmed winner, there are at most $2n^3\cdot n\cdot 10n/\ln n$ pairs of choices. When $W$ supplies the harmful reversal $y\to x$ (changed to $x\to y$), the harmed winner must be $y$, selected at some other uncovered test $V$ containing $x$. The option at $V$ may reverse any loss of $y$ there. There are at most $G(y,x)\le 10n$ such tests per choice at $W$. Multiply the two counts separately by $(8/n^3)^2$ to obtain the assertion.

For events of the second kind containing a given choice $(W,x)$ attacking one winner of $Y$, count the possible options for each of the other winners. For $s\le n$, the sum of these counts is at most $\eta ns$, so their product is at most $(2\eta n)^{s-1}$ by AM–GM for $s\ge2$, and the empty product is one. For any $s$, each winner has at most $10n^2/\ln n$ possible attackers by summing $F$ over the targets. Dropping distinctness only in estimating the number of options, the total weight at the variable $W$ from the second kind for $s<k$ is bounded by
$$
 8\eta\left(
  \sum_{j=0}^{n-1}g_j(16\eta/n^2)^j+
  \sum_{j=n}^{k-2}g_j(80/(n\ln n))^j\right).
$$
Since $\lambda\le n^2$, the first sum is at most $1+\sum_{j\ge1}(16e\eta/j)^j$, and the second tends to zero by a geometric comparison with ratio $80e/\ln n$. For $s\ge k$ all such events even without specifying $W$ have total weight at most $A(80/(n\ln n))^k=o(1)$.

Fix $\eta$ small enough that the sum of all weights at each variable is below $1/4$. Join events sharing a variable. For an event using $j$ variables the product of one minus the weights of its neighbors is at least $(3/4)^j$, by taking the product separately at each variable. The asymmetric Lovász local lemma gives positive probability of avoidance, proving (1) once the counts hold. Indeed, if weights $w_i<1$ satisfy $\Pr(E_i)\le w_i\prod_{h\sim i}(1-w_h)$, the conditional probability of an event given avoidance of any subfamily of others is at most its weight. Induct on the size of the subfamily, conditioning first on avoiding nonneighbors, which leaves the probability unchanged. Further conditioning costs at most the reciprocal of the displayed product by the smaller cases. Positivity follows by multiplying the complementary bounds.

## Common estimates for proving the counts

As in the [list argument](repair.md), with high probability every test has between $n^3/4$ and $2n^3$ outside vertices losing at most once to it, and any two distinct tests with fewer than $k$ winners each intersect in at most $3n/4$ places. Indeed the pool mean is $(M-n)(n+1)p\sim Ln^3$, so both binomial tails cost $e^{-\Omega(n^3)}$ per test by Chernoff. Call tests with intersection at most $3n/4$ separated. The estimates below are for joint occurrence with these good conditions.

Fix a family of $t\le n^3$ distinct pairwise separated tests and a set $U$ of polynomial size containing them. Divide them into groups of sizes $t_i$. For group $i$ require at most $d_i$ vertices outside $U$ beating at least one test of the group, with $0\le d_i\le t_i\lambda$. The probability is at most
$$
 e^{-t\lambda+o(1)}\prod_{i:d_i>0}(et_i\lambda/d_i)^{d_i}.                \tag{2}
$$
For each outside vertex let $I_i$ indicate success in group $i$. For $0\le z_i\le1$,
$$
 \mathbb E\prod_i z_i^{I_i}\le
 1-\sum_i(1-z_i)t_i p+\binom t2 p2^{-n/4}.
$$
Indeed, independently mark each **group** with probability $1-z_i$ and apply the first two inclusion-exclusion terms over the individual tests for the probability of beating some test from a marked group. Distinct test successes cost at most $p2^{-n/4}$ jointly by separation. Take products over outside vertices and set $z_i=d_i/(t_i\lambda)$ in Markov's inequality, by a limit for zero caps. The error is uniform over all sizes used here. These exterior games are independent of games internal to $U$.

For the internal counts we assign tests one at a time, keeping an exposed set $Q$ containing all assigned labels so far. All games within $Q$ can be exposed. A new test $T$ containing a specified label $v$ has $An/M$ choices. Write $u=|(T\setminus\{v\})\cap Q|$. As in the list argument, summing over **all** choices for the purpose of an upper bound gives
$$
 \mathbb E 2^u\le(1+(n-1)/(M-1))^{|Q|}\le2.
$$
Hence if a specified player of $Q$ outside $T$ must beat all of $T\setminus\{v\}$, the sum over choices weighted by the probability of the fresh games is at most $4pAn/M$, using $2p2^u$ per choice. Allowing one loss on these games multiplies the bound by at most $n$. After each assignment expose the remaining games inside the enlarged set. The bounds are uniform over these histories and can be iterated. The final exposed set will be $U$. In every count the exterior condition is bounded for each fixed configuration before summing the interior weights, so the separation restriction may be dropped in the interior count.

## The two arc counts

Start with $Q=\{y,x\}$. To count $m$ distinct tests contributing to $F(y,x)$, each new test contains $y$ and $x$ must beat the rest. For $G(y,x)$ each new test contains $x$ and $y$ can lose once to the rest. Every test is uncovered, giving a zero cap in (2). Dividing by $m!$ to count unordered collections, the bounds per ordered pair are
$$
 e^{o(1)}(4pnB/M)^m/m!,\qquad e^{o(1)}(4pn^2 B/M)^m/m!
$$
respectively. Since $pnB/M\le2\alpha$, the first bound with $m=\lceil 10n/\ln n\rceil$ and the second with $m=10n$ both absorb $M^2$ choices for sufficiently small $\alpha$. This proves count 1.

## Attacks on a covered test

Let $Y$ have $1\le s\le n$ winners. First we bound repetitions of a single uncovered $W$ in $H(Y)$. Put
$$
 l_s=\begin{cases}
 8 &s\le\sqrt n,\\
 \lceil 12\ln n\rceil &s>\sqrt n.
 \end{cases}
$$
With high probability $|Y\cap N(W)|<l_s$ simultaneously for all such $Y,W$. Indeed the sum of probability bounds for a fixed $s$ is at most
$$
 e^{o(1)}B^2 g_s\binom n{l_s}((n+1)p)^{l_s}=o(1/n).
$$
Choose $Y,W$, use (2) with the two exterior caps $s,0$, and require $l_s$ specified members of $Y\setminus W$ to lose at most once to $W$, using mutually independent internal games. The estimate follows from $\ln B=2Ln+O(\ln n)$ and $\ln g_s\le s(1+2\ln n)$.

Suppose $H(Y)>\eta ns$. Set $t=\lfloor\eta ns/(2l_s)\rfloor$. There are at least $(\eta ns/2)^t$ ordered lists of attacking options with distinct uncovered tests, since using one test removes fewer than $l_s$ options. Count these lists over all $Y$. First assign $Y$ in $A$ ways and its $s$ winners, paying $\binom Ms p^s\le g_s$ after testing the games to $Y$. Put $Y$ and the winners in $Q$. For each new uncovered test $W$ choose the attacked winner $y$ and the candidate $x\in Y$ in at most $sn$ ways. Require $y\in W$ and $x$ to beat the rest at cost at most $4pAn/M$. We may take the exterior cap zero on all $t+1$ tests, as the winners of $Y$ are already internal. Dividing by the preceding list count leaves probability at most
$$
 e^{o(1)}B g_s (8pnB/(\eta M))^t
 \le e^{o(1)}B g_s(16\alpha/\eta)^t.                           \tag{3}
$$
For $s\le\sqrt n$ we have $t\ge\eta n/17$ for large $n$ and $\ln g_s=o(n)$. For $s>\sqrt n$ we have $t\ge\eta ns/(30\ln n)$ for large $n$, and $\ln(Bg_s)=O(n+s\ln n)=o(t)$. Taking $\alpha$ sufficiently small makes the sum in (3) tend to zero. This proves count 2.

## Attacks from one uncovered test

Finally suppose that $J_s(W)>\eta n^3g_{s-1}$, with $1\le s<k$. Put $t=\lceil n^{3/2}\rceil$. Each $Y$ contributes at most $n$ choices, so there are at least $(\eta n^3g_{s-1}/2)^t$ ordered lists of pairs with all $Y$ distinct. Here $nt=o(n^3)$ and $g_{s-1}\ge1$.

Start with $W$ and $Q=W$. In each step specify $x\in N(W)$, with its unique loss $y$ in $W$. Choices inside $Q$ cost at most $|Q|$, and choices outside cost at most $Mnp$ on exposing games against $W$. For each summand expose only the selected exterior candidate’s games against $W$, leaving its games with other new labels unexposed. In total this is at most $3n^3$ since $|Q|\le n(t+1)$. Choose $Y$ containing $x$ with $y$ beating all of $Y$, paying at most $4pAn/M$ by the internal estimate. Enlarge $Q$ to include $Y$ before continuing.

Use (2) with a zero cap at $W$ and cap $t(s-1)$ on the group of all $Y$, since one winner of each is already in $W$. This contributes at most $\exp(-(t+1)\lambda+o(1)) g_{s-1}^t$. Summing over the root and dividing by the list count gives at most
$$
 e^{o(1)}B(24pnB/(\eta M))^t
 \le e^{o(1)}B(48\alpha/\eta)^t .
$$
For sufficiently small $\alpha$ this tends to zero even summed over $s$. This proves count 3 and the theorem.

[The finite program](simultaneous.py) enumerates all choices in the retained instances and compares occurrence of the two event types with direct recomputation after the reversals. In [the output](simultaneous.txt), first and second count distinct prescriptions per tournament, multiple counts prescriptions of the second kind involving more than one variable, and avoiding counts selections avoiding both types. The proof is probabilistic and uses none of the finite computations.

OpenAI Codex (GPT-6) developed and drafted this proof under the submitter's direction.
