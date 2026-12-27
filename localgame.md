# The leading threshold is unchanged by local multiplicity profiles in a random tournament

Tony Montero Canete · 27 December 2026 · [Erdős problem 902](https://erdosproblemaday.com/problem/902)

Use the [game with recomputed multiplicities](restricted.md). In addition to the profiles of the [original game](margins.md), the first player may choose any subset $U$ of the whole tournament, use its actual minimum multiplicity $m_t(U)$ at any depth $1\le t\le\min(n,|U|)$ with $m_t(U)>0$ and use a profile on $U$ satisfying
$$
 \sum_{y\in U}D(b_y\Vert c)\le t\ln(1/c)-\ln(M/m_t(U)),\quad c\le b_y\le 1,\quad 0<c<1.
$$
Put $b_y=0$ elsewhere. A response is any distribution of a subset of the active set, retaining each active row with probability at most $1-b_y$. Only this distribution, conditional on the past, has to respect the margins. Both players know the full tournament. It supplies multiplicities for the first player and does not prescribe joint retention outcomes. In particular this is not a search oracle in which a zero multiplicity itself ends the game.

**Theorem.** Let $A_*$ be the [elementary counting constant](margins.md). Take a fair random tournament on $M$ vertices with $\ln M=n\ln2+O(\ln n)$. For an absolute $D>0$, if
$$
 M\ge (A_*+D\ln n/n)n2^n,
$$
then with probability tending to one the second player can prevent an empty set on every path of $n$ rounds. For $M<T_n$ in the notation of [the original game](margins.md), the first player can reach the empty set with positive probability against every strategy, even without the local profiles. Here $T_n=(A_*+O(1/n))n2^n$. Thus the leading threshold in this game is exactly $A_*$. In particular the separation in [the previous note](restricted.md) holds already for every fixed $M/(n2^n)>A_*$ and more generally above the displayed bound whenever $\limsup M/(n^22^n)<\ln2$.

The lower side follows directly from the finite threshold of the original game. We prove the upper side. Use $C=1/2$ so that $M\ge Cn2^n$. All high-probability properties below concern the initial tournament. The response strategy will satisfy the claimed bounds for every possible sequence of sampled subsets on its support.

## Three simultaneous properties

Write $\mu_t=M2^{-t}$, $k=\lceil2\log_2 n\rceil$. For vertex $i$ let $O_i$ be the set it beats. With probability tending to one we have the following.

1. For every set $I$ of $k$ distinct players, $|\bigcap_{i\in I}O_i|\le 2M/n^2$. Indeed its size has the binomial law with parameters $M-k,2^{-k}$, and a Chernoff bound beats the union bound over $M^k$ choices.
2. There is $q=1/2+O_C(\ln n/n)$ with $q>1/2$ such that $m_t(U)\le Mq^t$ for all $1\le t\le\min(n,|U|)$. Indeed for fixed $T$ of size $t$ the law of $|D(T)|$ is binomial with parameters $M-t,2^{-t}$. A union bound over at most $n M^n$ choices, using Chernoff, gives $|D(T)|\le (1+n^{-3})\mu_t$ for $t\le n/2$ since $\mu_t$ is exponentially large there. For $t>n/2$, Markov's inequality applied to $2^{|D(T)|}$ gives $|D(T)|\le 2\mu_t+3n^2$ simultaneously with high probability, since the tail per set is at most $e^{\mu_t}2^{-2\mu_t-3n^2}$. The ratio to $\mu_t$ is $O_C(n)$ as $\mu_t\ge Cn$. Thus $q=e^{4\ln n/n}/2$ suffices for large $n$.
3. For every set $W$ of size at least $n^3$ in which fewer than $k$ players of the tournament beat at least $(1-2/\sqrt n)|W|$ of its members, we have
$$
 m_t(W)\le A_t(W)\le (1+n^{-3})\mu_t+k+o(1)\qquad (1\le t\le n), \tag{1}
$$
where $A_t$ denotes the average over the $t$-sets.

For the third property fix any $n^3$-set $H$. Define $Y_{it}(H)=\binom{|O_i\cap H|}t/\binom{|H|}t$. Zero any term for which $i$ beats at least $(1-1/\sqrt n)|H|$ members of $H$. Each truncated term is at most $e^{-t/\sqrt n}$. The outside terms are independent and have total mean at most $\mu_t$. By a multiplicative Chernoff bound after rescaling, the probability of exceeding $(1+1/(2n^3))\mu_t$ is at most
$$
 \exp(-\Omega(\mu_t e^{t/\sqrt n}/n^6)).
$$
The exponent in magnitude is at least $\Omega(C e^{\sqrt n}/n^5)$, since $2^{-t}e^{t/\sqrt n}$ decreases in $t$ for large $n$. This permits the union bound over all $nM^{n^3}$ choices. The inside sum is at most $n^3e^{-t/\sqrt n}\le\mu_t/(2n^3)$ for all large $n$ by the same estimate.

For a larger $W$, average this uniform bound over a uniform $n^3$-subset $H$ of $W$. The untruncated averages reproduce $A_t(W)$. For a player beating less than $(1-2/\sqrt n)|W|$ of $W$, the probability of being truncated in $H$ is at most $e^{-2n^2}$ by Hoeffding for sampling without replacement. The other players contribute at most $k$ in total under the hypothesis. This proves (1), with $o(1)$ uniform.

## Early rounds

Put $d_j=M2^{-j}$ and $J_0=\lceil8\log_2 n\rceil$. From round zero through $n-J_0$ we will keep the active set $R$ close in size to $d_j$, without letting it become concentrated in the common wins of $k$ players. For the inductive estimates suppose $d_j/2\le |R|\le2d_j$ and
$$
 \max_{|I|=k}|R\cap\bigcap_{i\in I}O_i|\le (2/n^2+2j/n^3)d_j. \tag{2}
$$
These bounds hold initially. In these rounds $d_j\ge Cn^9$.

We claim that any permitted profile has
$$
 \sum_{y\in R}(b_y-1/2)_+=O_C(d_j\ln n/n^2). \tag{3}
$$
For use here and below, whenever a profile with baseline $c$ satisfies $\sum_{y\in U}D(b_y\Vert c)\le t\ln(q/c)$ for $c\le q<1$, the binary divergence inequality in [restricted.md](restricted.md) gives $\sum_{y\in U}(b_y-q)_+\le t$. This also holds at equality $c=q$. The original profiles use $q=1/2,t=n$.

For a local profile write $W=R\cap U$. If $|W|<d_j/n$, property 2 and the preceding inequality cost at most $n+(q-1/2)|W|$, which gives (3). Otherwise $|W|\ge n^3$. If $k$ players each beat at least $(1-2/\sqrt n)|W|$ of $W$, their common wins there would contain at least $(1-2k/\sqrt n)|W|$, contradicting (2). Therefore (1) applies to $W$, and $m_t(U)\le m_t(W)$ since $W\subseteq U$. It follows that
$$
 m_t(U)\le M(1/2+O_C(k/n^2))^t.
$$
Indeed for $t\le n/2$ the ratio to $\mu_t$ is at most $1+O(n^{-3})$ and above $n/2$ it is at most $1+O_C(k/n)$. Thus the left side of (3) is at most $n+O_C(kd_j/n^2)$, proving the claim.

The response first samples rows in $R$ independently with probabilities
$$
 (1-n^{-3})\min(1/2,1-b_y).
$$
Condition this draw on the count in $R$ and the counts in all sets $R\cap\bigcap_{i\in I}O_i$, $|I|=k$, being within $d_j/n^3$ of their respective expectations. Hoeffding and a union bound give failure probability at most $2(1+M^k)e^{-d_j/n^6}<n^{-3}$ for large $n$. Conditioning therefore leaves every retention probability at most $1-b_y$, as required. The counts in (2) rise above half their previous values by at most $d_j/n^3$, precisely giving (2) with $j+1$. The size on every path satisfies
$$
 |R_{j+1}|=|R_j|/2+O_C(d_j\ln n/n^2),
$$
by (3). Dividing by $d_{j+1}$ and summing up to $j+1\le n-J_0$ gives size ratio $1+O_C(\ln n/n)$. This closes the induction for all sufficiently large $n$.

## The last logarithmically many rounds

Keep $q=e^{4\ln n/n}/2$ from property 2 for the base case. For $|U|\ge1.1n$ use the sharper $m_t(U)\le M(q')^t$, where $q'=e^{4/n}/2$. Indeed apply (2) of [restricted.md](restricted.md) with $K=1.1$, $a=11$. For $t\le n-\sqrt n$ the ratio to $\mu_t$ is at most $1+n^{-3}+O(2^{-\sqrt n})\le e^{4/n}$. For larger $t$ the ratio is at most $1+11/C+o(1)=23+o(1)<e^{4t/n}$. Include this additional simultaneous event among the high-probability properties of the tournament. Put $\tau=24/n$. With $J_0$ rounds left, switch permanently to the interval rounding response of [margins.md](margins.md). Define
$$
 S_1=n+1,\qquad S_j=\lceil n(1+\tau)G(S_{j-1}/n)\rceil\quad(2\le j\le J_0),
$$
using the function $G$ defined there. We claim that if with $j$ rounds left there are at least $S_j$ rows, then this response prevents emptying.

Consider any $xn$ of the active rows. For the estimate replace every zero request outside $U$ by $c$, which only decreases the sum of retention probabilities. For an original profile take $U$ to be the whole vertex set. With $b$ the mean of the resulting requests among these rows, Jensen and property 2 give $xD(b\Vert c)\le\ln(q/c)$, since $t\le n$ and $c\le q$. For $x>1$ this excludes $b=1$. If $xb>1$, maximizing over the baseline as in [margins.md](margins.md) gives
$$
 F(x)-F(xb)\ge\ln(1/q).
$$
For $x=1+1/n$ this last inequality is impossible for large $n$, since $F(x)\to0$. Thus the expected number retained among any $n+1$ rows is at least one, and rounding on the full active set retains at least one. This proves the base.

For $j\ge2$ write $z=S_{j-1}/n$, $X=G(z)<3z$ and $H_z(x)=F(x)-F(x-z)$. If a local profile uses $|U|<1.1n$, the total retention expectation is at least $S_j-1.1n\ge S_{j-1}$, since $G(z)-z\ge G(1)-1>1.1$ by $G'>1$ and $G(1)=2.562183\ldots$. Otherwise the above Jensen and optimization argument holds with $q'$ in place of $q$, also for original profiles. For $x\ge X$,
$$
 -H_z'(x)=\int_0^1\frac{z\,du}{(x-u)(x-z-u)}\ge z/x^2.
$$
Consequently $H_z((1+\tau)X)\le\ln2-\tau/(3(1+\tau))\le\ln(1/q')$ for large $n$. Take $xn=S_j$. If $xb>1$ we have $F(x)-F(xb)\ge H_z(x)$, implying $x(1-b)\ge z$. This conclusion also holds for $xb\le1$ as $x-z>1$. Rounding retains at least $S_{j-1}$ rows in total, proving the induction.

Finally $G(\lambda z)\le\lambda G(z)$ for $\lambda\ge1,z\ge1$ by $G'<2$ and $G(z)>2z$ from [margins.md](margins.md). With $a_1=1$, $a_j=G(a_{j-1})$, it follows that
$$
 \frac{S_j}{n a_j}\le(1+\tau)\frac{S_{j-1}}{n a_{j-1}}+\frac{1}{n a_j}.
$$
As $a_j\ge2^{j-1}$, the ratio at $J_0$ is at most $(1+\tau)^{J_0}(1+2/n)=1+O(\ln n/n)$. Since $a_{J_0}\le2^{J_0}A_*$, the size guarantee from the early rounds is at least $S_{J_0}$ for sufficiently large absolute $D$. This proves the theorem.

**Limitation.** The conclusion concerns an adversary preserving only individual conditional probabilities. Real surviving sets are intersections of columns of a single orientation. This argument does not provide those columns.

OpenAI Codex (GPT-6) developed this proof under the submitter's direction.
