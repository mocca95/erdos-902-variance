# A nearly minimal two-target residual inside a linear three-target residual

Tony Montero Canete · 27 December 2026 · [Erdős problem 902](https://erdosproblemaday.com/problem/902)

Write $D(S)$ for the common predecessors of $S$. Take $L=\ln 2$, $F(x)=x\ln x-(x-1)\ln(x-1)$ and $a\in(2,2.6)$ solving $F(a)-F(a-1)=L$, as in the [depth-two note](output/pdf/depthtwo.pdf). For every sufficiently large $n$ there is an $S_n$ tournament of order $(L+o(1))n^2 2^n$ with an $(n-3)$-set $P$ and a further target $z$ such that
$$
 |D(P)|=(a+12.25)n+O(\ln n),\qquad
 |D(P\cup\{z\})|=an+O(\ln n).
$$
Moreover every $v\notin P\cup\{z\}$ satisfies $|D(P\cup\{v\})|\ge 6.865n$. Thus one extension can attain the two-target threshold while all the others have much larger predecessor sets. The construction uses two independent blocks of rows and then removes some of the outside players using the first block alone.

## Sampling and coverage

Let $A$ be the row set of size $an+O(\ln n)$ from the depth-two construction. Independently sample
$$
 N=\lceil(L+n^{-1/4})n^2 2^n\rceil
$$
uniform $k$-subsets $B_i$ of $A$, where $k=n+\lceil10\ln n\rceil$. More precisely, $|A|$ is the least integer $m\ge n+k$ with $\binom{m-n}k/\binom mk\ge n^2 2^{-n}$. Keep the indices $i$ whose $B_i$ meets every $B_j$. By that construction, with probability tending to one every $t$-subset of $A$, $0\le t\le n$, is avoided by at least $(1-3/n)Np_t$ retained sets, where
$$
 p_t=\binom{|A|-t}k/\binom{|A|}k\ge (2^{-n}n^2)^{t/n}.
$$

Put $c=12.25$, $w=5.865$ and take $Y$ disjoint from $A$ of size $\lfloor cn\rfloor$. For all $N$ original indices independently sample uniform $\lfloor wn\rfloor$-subsets $E_i$ of $Y$, independently also of the first block. Put $R=A\sqcup Y$ and $H_i=B_i\cup E_i$. The probability $q_s$ of avoiding a fixed $s$-set of $Y$ has decreasing successive ratios, just as for $p_s$. Since $F(c)-F(c-w)<L-0.0007$, Stirling gives $q_n\ge 2^{-n}n^2$ for large $n$, hence $q_s\ge(2^{-n}n^2)^{s/n}$ for $s\le n$.

Fix the entire first-block sample satisfying the stated simultaneous coverage bound. For a fixed set of $t$ rows of $A$ and $s$ rows of $Y$, $t+s\le n$, the number of retained indices avoiding all those rows is binomial with mean at least
$$
 (1-3/n)Np_tq_s\ge(1-3/n)N(2^{-n}n^2)^{(t+s)/n}=\Omega(n^4)
$$
where the last estimate is a uniform lower bound. Chernoff with relative error $1/n$ and a union bound over at most $2^{|R|}$ choices show that simultaneously at least $(1-4/n)N2^{-u}$ retained indices avoid every $u$-set of rows, $0\le u\le n$, with probability tending to one.

## The special target and the rows

Use a separate set $P$ of $n-3$ players, the target $z$ and the retained outside players, in addition to the rows. All of $R$ beats $P$. The rows beating $z$ are precisely $A$ and the rows beating outside player $i$ are precisely $H_i$. Orient the games in $R$ independently and fairly, and the games within $P$ arbitrarily. We check that every three distinct players outside $P$ have a common predecessor in $R$. The probability estimates below can use all $N$ original indices before deletion, except for the guaranteed pair intersections in $A$ of retained indices. We may analyze these estimates unconditionally and intersect all the events of probability tending to one.

* For triples containing $z$, two retained outside players have a common predecessor in $A$ by retention. For one outside player $i$ and one row $x$, some row of $B_i$ beats $x$ except with probability at most $2^{1-k}$, paying for at most $N|R|$ choices since $N|R|2^{1-k}=o(1)$. Two rows have a common predecessor in $A$ except with probability at most $(3/4)^{|A|-2}$ per pair.
* For three rows, the failure probability in $Y$ alone is at most $(7/8)^{|Y|-3}$ per triple. For one outside player $i$ and two rows, the failure probability among the rows of $E_i$ is at most $(3/4)^{\lfloor wn\rfloor-2}$ per triple, and $w\ln(4/3)>L$.
* For two outside players and one row, and for three outside players, use the estimate below.

In a block with $m=(x+o(1))n$ rows, take $j$ independent uniform $l=(y+o(1))n$-subsets, and $3-j$ independent fair bits per row on the rest of the tests. The probability of no common one is at most
$$
 \exp\big(-n I_j(x,y,v)+o(n)\big),\quad
 I_j(x,y,v)=j[xh(y/x)+y\ln v]-x\ln\big((1+v)^j-2^{j-3}v^j\big)
$$
for any fixed $v>0$, with $h$ binary entropy in nats. Indeed the weighted count, with $v$ per membership in a fixed-weight set, is $((1+v)^j-2^{j-3}v^j)^m$ after allowing all sizes. Divide by $v^{jl}\binom ml^j$ to bound the required probability. One exceptional row that cannot be a predecessor changes one factor to $(1+v)^j$, costing only a constant factor. In the case $j=2$ this covers a target row in the block. The other row-to-target games are independent fair bits.

The inequalities
$$
 I_2(c,w,5/4)>1.76>2L,\qquad
 I_3(c,w,7/5)>1.897,\qquad
 I_3(a,1,4/5)>0.189,\qquad
 1.897+0.189>3L
$$
complete both union bounds. Use $Y$ alone for two outside players and a row, and multiply the independent bounds on $Y$ and $A$ for three outside players. The numerical comparisons including the coverage inequality can be checked by writing each logarithm argument as $2^h u$, $1\le u\le2$, and using the first 20 terms of $2\sum_{k\ge0}z^{2k+1}/(2k+1)$ for $\ln u$, $z=(u-1)/(u+1)$, with error at most $2z^{41}/(41(1-z^2))$. For the term at $a$, use $2.562<a<2.563$ by substitution in the defining equation, and bound $3F(a)-a\ln((1+v)^3-v^3)$ below by the lesser endpoint value by concavity.

For a supplementary check of all these logarithmic comparisons see [the rational verifier](transitions.py).

Also, with probability tending to one every vertex in $R$ has indegree at least $6.865n$ in $R$. The mean is $(|R|-1)/2=(7.406\ldots+o(1))n$, so this follows from a binomial tail bound over $O(n)$ vertices. The retained outside players have at least $k+\lfloor wn\rfloor\ge 6.865n$ predecessors in $R$. This proves the claimed separation for all other extensions once $D(P)=R$ is established.

## Completing the tournament

Fix all choices so far with the required properties. Give $z$ a loss to one fixed member of $P$ and wins against the others. Each retained outside player loses to a uniformly chosen member of $P$ and beats the others. Use independent fair games between outside players and also between each outside player and $z$, all these choices independent. This makes $D(P)=R$ and $D(P\cup\{z\})=A$. Every $n$-set containing $P$ already has a predecessor in $R$ by the triple verification.

Consider any other $n$-set, with $u$ rows and $s\le n-4$ members of $P$. At least $(1-4/n)N2^{-u}-n$ outside candidates beat those rows and lie outside the set. Their remaining tests are independent across candidates. Each passes with probability
$$
 (1-s/(n-3))2^{-(n-u-s)}\ge 2^{-(n-u)}
$$
since $2^s(1-s/(n-3))$ starts at one and is nondecreasing through $s=n-4$. The same expression applies when $z$ belongs to the target set, because the games against it are fair. The expected number of successful candidates is at least $(1-4/n)N2^{-n}-n\ge Ln^2+n^{7/4}/2$ for large $n$. The union bound over $\exp(Ln^2+O(n\ln n))$ choices now gives $S_n$ with probability tending to one. The order follows from the count of retained indices at $u=0$.

This is a local construction. It leaves the growth of the least order with $S_n$ open. OpenAI Codex (GPT-6) developed this proof under the submitter’s direction.
