# Counting sets of low multiplicity after a deletion and several reversals

Tony Montero Canete · 27 December 2026 · [Erdős problem 902](https://erdosproblemaday.com/problem/902)

Fix a tournament of minimum order with property $S_n$, where $n\ge2$. Here $S_n$ means the order is at least $n$ and each $n$ players have a common predecessor.

Let $D(T)$ be the set of players who beat all of $T$, and say that $T$ is private at $x$ if $D(T)=\{x\}$. All tests have size $n$. Write $M=f(n)$ for the least order of a tournament on at least $n$ players with every test covered. Every player of such a tournament has a private test by deletion. Write $b_j$ for the number of tests having $j$ winners, and $B=\sum_{j=1}^n b_j$. All logarithms are natural.

**Theorem.** In every tournament attaining $f(n)$,
$$
 B\ge (1+c-o(1))M,\qquad
 (1+c)\ln(1+c)-c\ln c=\ln2,\qquad c=0.29381537\ldots .
$$
In fact put $w_j(p)=-\ln(1-p^j)$, for $0<p<1$. For every fixed $p\in(1/2,1)$,
$$
 (b_1-M)w_1(p)+\sum_{j=2}^n b_j w_j(p)\ \ge\ M\ln(2p)-O_p(M\ln n/n).                 \tag{1}
$$
There is no assumption on the number of private tests at an individual vertex.

## A shared prefix

Let $P$ have size $n-s$ with $1\le s\le n$. Let $X$ be any set of players $x$ whose sole private test $C_x$ contains $P$. Uniqueness is required among all tests at $x$, including those which do not extend $P$. For any $x,v\in X$ with $v\to x$ there is some test $T$ such that
$$
 v\in T,\qquad \varnothing\ne D(T)\subseteq C_x\setminus P.                  \tag{2}
$$
Indeed delete $x$ and make $v$ beat all of $C_x$ by reversing its losses there. It already beats $P$ because $P\subseteq C_v$ and lies outside $C_x$ since $x$ beats $C_x$. This repairs the only surviving test which could lose all of its winners to the deletion. Minimum order forces failure of some test after the reversals. It must contain $v$, and $x$ cannot have beaten it because $v$ beats $x$. Every original winner must therefore lose an arc to $v$ in this operation, proving (2).

Choose any subfamily $\mathcal E$ of exceptional tests with at most $s$ winners, such that each player wins at most $L$ members of $\mathcal E$. For $x\in X$ put
$$
 A_x=C_x\setminus P,\qquad
 F_x=\{T\notin\mathcal E:x\in T,\ D(T)\cap P=\varnothing,\ |D(T)|\le s\}.
$$
There is a finite inequality
$$
 \sum_{x\in X}p^s\prod_{T\in F_x}(1-p^{|D(T)|})\le 2snL+1 .            \tag{3}
$$
To prove this, draw a directed edge from $x$ to $v$ whenever $v\to x$ in the tournament and some test in (2) belongs to $\mathcal E$. For each of the at most $s$ possible such winners there are at most $L$ tests, each providing at most $n$ choices of $v$. So the outdegree is at most $snL$. Every induced graph has average undirected degree at most $2snL$, hence greedy coloring in reverse order of repeatedly removing a low-degree vertex uses at most $2snL+1$ colors.

Take a random subset $R$ of the full player set by retaining each member independently with probability $p$. At $x$ ask for $A_x\subseteq R$ and $D(T)\not\subseteq R$ for every $T\in F_x$. Within any color class these events are disjoint. For if $v\to x$, (2) provides a $T\in F_v$ with $D(T)\subseteq A_x$. The events have probabilities at least the summands in (3). Indeed $x$ beats $A_x$ whereas each member of each $D(T)$ in $F_x$ beats $x$, so the first demand uses disjoint coordinates from all the others. The latter demands are all decreasing events and have intersection probability at least their product, by Harris's inequality. Summing proves (3).

For $X\ne\varnothing$, taking arithmetic and geometric means gives
$$
 \sum_{T\notin\mathcal E:\ D(T)\cap P=\varnothing,\ |D(T)|\le s}|T\cap X|w_{|D(T)|}(p)
 \ge |X|\left[\ln\frac{|X|}{2snL+1}+s\ln p\right].                    \tag{4}
$$

## Counting at the empty prefix

Use $s=n$, $P=\varnothing$, $L=2$. Take for $X$ all players with just one private test. At every player select its sole private test if it has just one, and any two of its private tests otherwise. This gives an exceptional family $\mathcal E$ of size $2M-|X|$. For nonexceptional tests with at most $n$ winners, (4) and $|T\cap X|\le n$ give a total weight at least
$$
 |X|\ln(2p)-O(M\ln n/n).
$$
Here $M\ge 2^n$ by iterated halving, and $|X|\ln(|X|/M)\ge-M/e$, including $X=\varnothing$ by continuity. Since $w_1(p)\ge\ln(2p)$, adding the two disjoint contributions and subtracting $Mw_1(p)$ proves (1).

Apply (1) with $p=1/(1+c)$. The defining equation of $c$ gives $\ln(2p)=c w_1(p)$, and $w_j(p)\le w_1(p)$ for every $j\ge1$. This proves the theorem, with error $O(M\ln n/n)$. The left side of the defining equation increases strictly from zero to $2\ln 2$ for $0<c\le1$, so $c$ is well defined.

The theorem constrains the number of tests with few winners. It gives no improvement to the order of growth of $f(n)$ on its own.

OpenAI Codex (GPT-6) developed and drafted this proof under the submitter’s direction.
