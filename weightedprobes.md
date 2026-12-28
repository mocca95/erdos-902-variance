# Fractional packings of transversals after prescribed deletions

Tony Montero Canete · 28 December 2026 · [Erdős problem 902](https://erdosproblemaday.com/problem/902)

Let $T$ be a tournament on $M\ge n$ players with $S_n$, meaning that every $n$ players have a common predecessor. Write $D(Y)$ for the players beating all of $Y$. A level-$j$ transversal meets every $D(Y)$ for $|Y|=j$, including tests involving members of the transversal. Write $\tau_j$ for its minimum size.

We show that nearly minimum transversals can avoid prescribed players and still form a nearly optimal fractional packing inside a larger minimum transversal. The packing can control every intermediate restriction. We also bound the probability of large intersections with **any** set of players. The proof adds weighted samples to the [probe coupling](probes.md).

## Statement

Assume $M\le n^2 2^n$. Fix $0<a<b<1$ and integers $1\le L\le K$ with
$$
 W=1+\ln\frac{M}{2^{n-1}\tau_1},\qquad LKW=o(n).
$$
For all but $o(n)$ levels $j\in[an,bn]$, the following holds for every minimum level-$j$ transversal $B$, every $1\le k\le K$ and every $U\subseteq B$ with $|U|=o(n2^k)$. Put $m=|B|$ and $l=\min(k,L)$.

Fix $0<\beta<2\ln2-1$. There is a probability law on ordered lists of $k$ distinct targets outside $B$. Write
$$
 R_i=B\cap D(\{y_1,\ldots,y_i\}),\quad R_0=B.
$$
For each possible $R_k$ fix **any** inclusion-minimal level-$(j-k)$ transversal $H\subseteq R_k$. These exist by padding shorter tests. Under the same law the following assertions hold.

* On every path, $R_k\cap U=\varnothing$ and $|R_i|=(1+o(1))m2^{-i}=(1+o(1))\tau_{j-i}$ for all $i$. Thus $|H|=(1+o(1))\tau_{j-k}$.
* For every player $x\in B$ and every $1\le i\le k$,
$$
                 \Pr(x\in R_i)\le(1+o(1))2^{-i}.                         \tag{1}
$$
* Put $s=\lfloor\beta n\rfloor$. For some $\epsilon=o(1)$, **simultaneously** for all $F\subseteq B$ and $0\le p\le1$,
$$
 \Pr\big(|H\cap F|\ge p|H|\big)
 \le 4\Pr\big(\operatorname{Bin}(s,q_F)\ge(p-\epsilon)s\big),
 \qquad
 q_F=\min\{1,(1+\epsilon)2^{k-l}|F|/m\}.                                 \tag{2}
$$
The same inequality holds for $R_k$. In particular the mass of each individual $H$ is at most $2^{-(\beta-o(1))nl}$.
* For any prescribed sequence $C_i\subseteq B$ of level-$(j-i)$ transversals,
$$
             \Pr(C_i\subseteq R_i\text{ for all }1\le i\le k)
                        \le 2^{-(1-o(1))nk}.                            \tag{3}
$$
* For any prescribed group of players $F\subseteq B$ and $1\le h\le k$,
$$
 \Pr(F\subseteq H)\le \Pr(F\subseteq R_k)
 \le 2^{o(n)h}\prod_{i=k-h+1}^{k}
 \left(1-\frac{2^{i-1}|F|}{(1+\epsilon)m}\right)_+^{(1-o(1))n},           \tag{4}
$$
where $z_+=\max(z,0)$. For instance, for fixed $k$ taking $h=k$ and $F$ equal to a possible $H$ gives an additional lower bound $\sum_{i=1}^k-\log_2(1-2^{-i})-o(1)$ on the negative base-two log of its mass divided by $n$.

The errors are uniform given a common upper bound tending to zero on $|U|/(n2^k)$ and fixed $\beta$. A diagonal choice of $\beta$ approaching $2\ln2-1$ gives the corresponding limiting exponent. By (1), scaling the law of $H$ by $(1-o(1))2^k$ gives a fractional packing, meaning that the total weight through any player is at most one. The total weight of any such packing inside $B$ is at most $m/\tau_{j-k}=(1+o(1))2^k$.

Taking $L=1$ allows $K=o(n/W)$. The full exponent in (3) concerns **sequences** of transversals. For individual final sets, (2) gives the full length $l=k$ when $K^2W=o(n)$, the range of the earlier probe count. The estimate for longer lists uses just a suffix. These facts leave the order of growth in Schütte's problem open.

## Levels and weights

By [the elementary recursions](traces.md#choosing-the-levels), $\tau_1\ge n+1$ and $\tau_i\ge2\tau_{i-1}+1$ for $i\ge2$. Hence $1\le W\le 1+\ln(2n)$. Put
$$
 A=\ln\frac{\tau_j}{2^K\tau_{j-K}}.
$$
Summing the nonnegative successive log ratios shows that the sum of $A$ over these levels is at most $K(W-1)$. Thus except at $o(n)$ levels we have $LA\le\sqrt{LKW/n}=o(1)$. We work at any level with $L(A+KW/n)=o(1)$. On every path, $|R_i|\ge\tau_{j-i}\ge e^{-A}m2^{-i}$.

Fix arbitrary nonnegative weights $w_{h,x}$ of total mass one on $\{1,\ldots,k\}\times B$. We first construct the law for a single weighted objective. If $U$ is nonempty, mix $w$ with the uniform law on $\{k\}\times U$, giving the latter mass $\alpha=o(1)$ with $|U|/(n2^k\alpha)=o(1)$. Call the result $\lambda$. For empty $U$ take $\lambda=w$.

At time $i$ define
$$
 \begin{split}
 v_i&=2^i |R_i|/m,\qquad z_h=2^h\sum_{x\in R_h}\lambda_{h,x}\quad(h\le i),\\
 r_i&=2^i\sum_{x\in R_i}\sum_{h>i}\lambda_{h,x},\qquad
 P_i=r_i+\sum_{h\le i}z_h.
 \end{split}
$$
Initially $P_0=r_0=v_0=1$. At $R=R_i$, let $a_y$ be the uniform fraction of $R$ beaten by $y$. When $r_i>0$, let $c_y$ be the fraction beaten under the law on $R$ proportional to $\sum_{h>i}\lambda_{h,x}$. If $r_i=0$ set $c_y=1/2$. For a target $y$ outside $B$,
$$
 v_{i+1}/v_i=2(1-a_y),\qquad P_i-P_{i+1}=r_i(2c_y-1).                   \tag{5}
$$
These identities allow the weighted samples to be charged only once over the whole path.

## The first $k-1$ targets

Choose an integer $d$ with $nA+KW=o(d)$ and $Ld=o(n)$, for instance the ceiling of $\sqrt{(nA+KW)n/L}$. Put $t=n-1-3d$. At each time $0\le i<k-1$, draw $t$ independent uniform samples of $R$, and independently $d_i=\lceil d r_i\rceil$ samples of the weighted law just defined. Zero samples require no law. We shall have $P_i\le1+o(1)$, so $t+d_i\le n-1$.

Choose $y$ uniformly among the common predecessors of all samples and call its law $q_0$. Every list of length $u\le n-1$ has at least $2^{n-1-u}\tau_1$ predecessors since these form a level-$(n-u)$ transversal. Therefore
$$
 q_0(y)\le\frac{\exp(B_y)}{2^{n-1}\tau_1},\qquad
 B_y=t\ln(2a_y)+d_i\ln(2c_y),                                        \tag{6}
$$
where terms of zero multiplicity are omitted. Retain only $y$ outside $B$ with $q_0(y)\ge1/(2M)$. These have $B_y\ge-W$. For any retained choice (5) and $\ln z\le z-1$ give
$$
 B_y\le t\ln(v_i/v_{i+1})+d(P_i-P_{i+1})+1.                            \tag{7}
$$
Indeed $4a_y(1-a_y)\le1$ and the rounding error in $d_i$ costs at most $\ln2$. Consequently for every prefix of $h\le k-1$ retained choices,
$$
 \sum_{i<h} B_{y_{i+1}}\le -t\ln v_h+d(1-P_h)+h,\quad
 d(P_h-1)\le tA+h(W+1),\quad t\ln v_h\le d+h(W+1).                    \tag{8}
$$
Here and below scores use the current restriction. Thus $P_h\le1+o(1)$ and $e^{-A}\le v_h\le1+O(d/n)$.

To verify the induction, at a prefix satisfying these bounds every player, including players in $B$, has
$$
 a_y\le1-\tau_{j-i-1}/|R|\le1-e^{-A}/(2v_i)\le1/2+O(d/n).
$$
By (6) the largest $q_0$ atom is at most $\exp(O(d+W))/M$. Since $m\le M2^{j-n}$, the retained mass is at least $1/2-o(1)$. Hence the next step exists and (8) applies. Also every retained $y$ has $|2a_y-1|=O(d/n)$ by (6) and $d_i\le 2d$.

Among the retained players take a bin $b=\lfloor B_y+W\rfloor\ge0$ of original mass at least $1/(8(b+1)^2)$. Such a bin exists by summation. Fix one by any deterministic rule and condition $q_0$ on this bin to obtain the transition $q_R$. The selected bin indices $b_i$ satisfy on every path
$$
                 \sum_{i<k-1}(1+b_i)=O(d)                              \tag{9}
$$
by (8), $v_{k-1}\ge e^{-A}$ and $P_{k-1}\ge0$. Earlier targets cannot recur since they lose to all of $R$.

## The last target

Let $u=|R_{k-1}\cap U|$. For nonempty $U$, the extra mass in $\lambda$ gives
$$
 u\le P_{k-1}|U|/(2^{k-1}\alpha)=o(n).
$$
Take one deterministic integer $e=o(n)$ so large that $d+u=o(e)$ uniformly over all paths, using this upper bound. Draw $t'=n-1-u-e$ independent uniform samples of $R=R_{k-1}$, and $e$ independent weighted samples, using uniform samples if $r_{k-1}=0$. Append **all** $u$ prescribed players. Again choose a uniform common predecessor. With $c_y=a_y$ for the extra uniform samples when $r_{k-1}=0$, the bound (6) now uses the score
$$
                       B_y=t'\ln(2a_y)+e\ln(2c_y)+u\ln2.
$$
The last summand accounts for the prescribed players. As before retain $y$ outside $B$ with $q_0(y)\ge1/(2M)$ and condition on the whole retained set. The mass retained is at least $1/2-o(1)$ since $B_y\le O(e)$ for all $y$. For retained $y$, $B_y\ge-W$ and $2a_y\le1+O(d/n)$ imply
$$
 |2a_y-1|=O(e/n),\qquad \ln(2c_y)\ge-O((W+d+u)/e)=-o(1).
$$
Thus $v_k=1+o(1)$ and $P_k\le1+o(1)$ by (5), also when $r_{k-1}=0$. Every path avoids $U$ at the last restriction and satisfies
$$
             \sum_{h=1}^k 2^h\sum_{x\in R_h} w_{h,x}\le1+o(1).           \tag{10}
$$

## The cost of the probe coupling

For the uniform sampling part of a step let $t_0=t$ or $t'$, let $\mu_R$ be uniform on $R$, and let $P_y^*$ be the conditional law of these $t_0$ samples given the original choice $y$. For the selected transition $q_R$,
$$
 P_y^*\le K_1\,\mu_{R\cap O_y}^{\otimes t_0},\qquad
 \mathbb E_{q_R}P_y^*\le K_2\,\mu_R^{\otimes t_0},
$$
where $O_y$ is the set beaten by $y$. One may take $K_1$ to be the maximum on the selected support of $\exp(B_y)/(2^{n-1}\tau_1 q_0(y))$, by the same calculation as (6) with the uniform samples fixed. Take $K_2$ to be the reciprocal of the selected mass. Thus $\ln(K_1K_2)=O(1+b_i)$ on early steps, and $O(e)$ on the last.

For clarity, the [loss observation estimate](traces.md#observations-of-losses) applied to these bounds gives, for $\delta=\max_{\operatorname{supp}q_R}|2a_y-1|$,
$$
 D_i=D_{\rm KL}\left(\mathbb E_{q_R}\mu_{R\cap D(\{y\})}^{\otimes s}
                       \ \middle\|\ \mu_R^{\otimes s}\right)
          =O_\beta(1+\ln(K_1K_2)+n\delta^2).
$$
Indeed the proof there with $\theta=1$ uses the [weighted comparison](interpolation.md) with a fixed erasure retention strictly between $\beta$ and $2\ln2-1$, an exponent just above one, and $\ln A_{\rm comparison}=O_\beta(\delta^2)$. It applies since $t_0/n\to1$ and the chosen targets are outside $R$. By (9) and $K\le n$ we need to account for $O(Kd^2/n)$ from the early steps if using the uniform bound on $\delta$. For the **last $l$ steps** the corresponding term is only $O(Ld^2/n)=o(d)$. Consequently
$$
           \sum_{k-l\le i<k-1}D_i=O_\beta(d),\qquad D_{k-1}=O_\beta(e). \tag{11}
$$

Start a uniform list $X_{k-l}$ of $s$ independent probes in $R_{k-l}$ given the earlier targets. Use the [successive couplings](probes.md#moving-the-probes) for these last $l$ steps. At each step couple the current list to the mixture in $D_i$ at mean Hamming distance at most $\sqrt{sD_i/2}$ given past targets, then choose the target by its posterior given the new list. Thus the original transition laws are unchanged and $X_i$ has law $\mu_{R_i}^{\otimes s}$ given the targets through time $i$. By (11), summing and using Cauchy–Schwarz on the early steps,
$$
          \mathbb E\,d_{\rm Ham}(X_{k-l},X_k)
                   =O_\beta(\sqrt{nLd}+\sqrt{ne})=o(n).                 \tag{12}
$$

## From probes to a common law

Choose $\eta=o(1)$ with $\eta^2 s\to\infty$ such that the distance in (12) exceeds $\eta s$ with probability $o(1)$. Discard target histories on which its conditional probability of exceeding $\eta s$ is greater than $1/4$. The discarded mass is $o(1)$. This conditioning preserves (10).

Fix $F$ and $p$. On any retained history with $|H\cap F|\ge p|H|$, the final list has at least $(p-\eta-o(1))s$ entries in $F$ with conditional probability at least $3/4$, by Chebyshev and $|H|/|R_k|=1-o(1)$. This also works for $R_k$. Thus on each such history the initial list of the suffix has at least $(p-2\eta-o(1))s$ entries in $F$ with conditional probability at least $1/2$. Before discarding histories and given only the targets through $k-l$, its count is binomial with parameter at most $e^A 2^{k-l}|F|/m$. This proves (2) after normalization with one $\epsilon=o(1)$ for all $F,p$. Taking $F$ equal to a possible $H$ and $p=1$ gives the atom bound by the binomial tail, since $q_F\le(1+o(1))2^{-l}$.

To see (3), condition on each prefix before discarding histories. If $C_{i+1}\not\subseteq R_i$ the required next event is impossible. Otherwise all $t_0$ uniform samples must avoid $C_{i+1}$, since they are beaten by the new target. This has probability at most $(1-\tau_{j-i-1}/|R_i|)^{t_0}=2^{-n+o(n)}$ before selecting the bin or retained set. Conditioning costs at most $K_2=\exp(o(n))$. Multiplication over the steps and the final normalization give (3). The same proof with $F$ in place of each $C_{i+1}$ on the last $h$ steps gives (4), since $|R_i|\le (1+\epsilon)m2^{-i}$ after enlarging $\epsilon$ if necessary. Here $t_0\ge(1-o(1))n$ uniformly.

Finally consider all laws on the finite set of histories satisfying the deterministic size and avoidance conditions and the probability bounds (2)–(4), with common error bounds as above. This is a compact convex set. For each probability vector $w$ we have produced such a law satisfying (10). Finite minimax applied to its expected left side gives one law for which every entry $2^h\Pr(x\in R_h)$ is at most $1+o(1)$. This proves (1).

Run `make weightedprobes` to execute [weightedprobes.py](weightedprobes.py) for [finite checks](weightedprobes.txt) of the weighted identities, conditional sampling and the transfer of group tails. The asymptotic proof is independent of these tests.

OpenAI Codex (GPT-6) developed and drafted this argument under the submitter's direction.
