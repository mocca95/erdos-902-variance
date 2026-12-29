# Reserves with one result per team

Tony Montero Canete · 29 December 2026 · [Erdős problem 902](https://erdosproblemaday.com/problem/902)

For the Schütte tournament problem let $f(n)$ denote the least tournament order $M\ge n$ for which every $n$ players have a common predecessor. With $A=\log_2(3/2)$,
$$
 \limsup_n \frac{f(n)}{n^2 2^n}\le(1-A^2)\ln 2= .4559652969658\ldots .          \tag{1}
$$
This strengthens the [active-team bound](active.md). The number of teams is exponential at an arbitrarily small fixed rate. Some reserve players use a single game against each whole team. As candidates they handle lists with many repeated teams. As targets they leave sufficiently many teams for uniform estimates, since the total number of listed reserves can be taken much smaller than the logarithm of the number of teams. This sharing across distinct tags is outside the converse in the active-team note.

## Construction

Fix $1/2<a<A$ and $C>(1-a^2)\ln 2$. Choose $1/2<\alpha<3/4$ with $L=\log_2(2\alpha)>a$, then $0<\beta<1/2$ with
$$
                4(1-\alpha)(1-\alpha\beta)>1.
$$
Write $K=\log_2(1/\beta)$. Choose constants in the following order.
* $0<\lambda<.01$ with $L(1-2\lambda)-a-\lambda>2\lambda K$.
* $0<c<\lambda/4$, $0<\rho<c/100$, $0<\delta<\rho/4$.
* $w>1/2$ with $\kappa=-\log_2(2(1-w))<\lambda/4$, then $p<1/2$ with $J=-\log_2(1-p)>.99$ and $\ln(2p)+\delta\ln(2w)>0$.

Use $d=\lfloor an\rfloor$, $V=\mathbb F_2^d$, $H=2^d$, $m=\lceil 2^{\rho n}\rceil$, $B=\lfloor Cn^2 2^n/(mH)\rfloor$. Main players $(i,t,x)$ have team $i\in[m]$, tag $(i,t)$ for $t\in[B]$, label $x\in V$. Each team has a fixed vector $v_i\in V$. Each pair of tags on teams $i<j$ gets a table $(b_0,b_1)$ with probabilities $(1,3,3,1)/8$ in order $00,01,10,11$. The first player beats the second when $b_{v_j^T x-v_i^T y}=1$. Games within teams are arbitrary.

* Each of $2^n$ team reserves has one fair result per main team, shared by every player on the team.
* Each nonzero $z\in V$ has $2^n/H$ hyperplane reserves. Each such reserve beats a whole tag on team $i$ with probability $\alpha$ if $v_i^T z=0$, and $\alpha\beta$ otherwise, separately at each tag.
* Each of $2^n$ guards $u$ has a fixed linear map $A_u:V\to\mathbb F_2^k$, $k=\lceil n^{1/4}\rceil$, and beats a main player with probability $p$ per index $(u,i,t,A_u x)$.

Guards beat reserves of both kinds with probability $w$. Games among guards and games among reserves are fair. Draw independently at distinct indices, treating a whole table as one draw. The total order is $M=(C+o(1))n^2 2^n$.

## Team vectors, maps and team games

For a set $S$ of at most $n$ teams, activate its members independently with probability $3/4$. For each nonzero direction $z$ let $W_z(S)$ be the probability of at least $3|S|/4-n^{3/4}$ activations and all active vectors perpendicular to $z$. In particular $W_z(S)\le 4^{-D_z(S)}$, where $D_z(S)$ counts the teams of $S$ with $v_i^Tz\ne0$.

Choose vectors so that the fraction perpendicular to every nonzero $z$ is within $n^{-2}$ of $1/2$, and for every $S$, after removing at most $2^l$ exceptional nonzero directions, $l=\lceil cn\rceil$,
$$
                   \sum_{\rm remaining}W_z(S)\le H 2^{-3|S|/4+.03 n}.          \tag{2}
$$
For independent uniform vectors the fraction estimate holds with high probability by Hoeffding. For fixed $S,z$ the expected weight is at most $2^{-3|S|/4+n^{3/4}}$ by conditioning on the active set. The weights on linearly independent directions are independent, as each depends only on the column of evaluations of that direction. Thus the expected sum of products over ordered independent $l$-tuples is at most $(H2^{-3|S|/4+n^{3/4}})^l$. If deleting the $2^l$ heaviest directions does not give (2), after every independent prefix of length less than $l$ the sum of weights outside its span exceeds the right side of (2). Iteration lower bounds the sum of products by the $l$th power of that right side. Markov's inequality and the union bound cost at most $(m+1)^n 2^{-l(.03n-n^{3/4})}=o(1)$.

Fix maps satisfying for every set $U$ of at most $n$ guards, with $r=\lceil n^{9/10}\rceil$,
$$
          \#\{z:\#\{u\in U:A_u z=0\}\ge r\}\le 2^r.                       \tag{3}
$$
With independent uniform maps, a failure requires $r$ independent vectors each killed by $r$ specified guards from one such set. The choices and probabilities give the bound $(n+1)2^{n^2}H^r 2^{nr-kr^2}=o(1)$.

There is also a single event of probability $1-o(1)$ for the team games. For every set $P$ of at most $\delta n$ team reserves, the teams beating all of $P$ number $(1+o(1))m2^{-|P|}$, and the fraction among them perpendicular to every given nonzero direction is $1/2+O(n^{-2})$. Both conclusions survive deleting any $n$ teams. Indeed each team survives independently with probability $2^{-|P|}$. Apply multiplicative Chernoff with relative tolerance $n^{-2}$ to the total and the perpendicular counts, whose expectations are at least $2^{(\rho-\delta)n}/3$. The number of choices of $P$ and direction is $2^{O(n^2)}$. We pay for failure of this event only once.

## Preliminary tests

For an ordered list of $n$ distinct players let $h$ count reserves of both kinds, $g$ count guards in a set $U$, $s$ count distinct main tags, $q$ count distinct main teams, $e=n-h-g-s$, $E=n-h-g-q$. Candidates are guards or reserves outside the list and main players on unoccupied teams. Use unconditional probabilities for the preliminary tests. If $h\ge \delta n$, each eligible guard succeeds with probability at least $2^{-n}(2p)^n(2w)^h$, so their independent trials have exponentially growing expected successes. The failure probability is summable over $M^n$ lists.

For $h<\delta n$ the success probabilities of a team reserve and a type-$z$ hyperplane reserve are respectively
$$
 2^{-n}2^{E-\kappa g},\qquad
 2^{-n}2^{e+Ls-\kappa g-KD_z},
$$
where $D_z$ counts distinct listed tags whose team vectors are not perpendicular to $z$. Trials are independent within each kind and type. Each population retains at least half its members. Unless
$$
 E\le\kappa g+4\log_2 n,\qquad e+Ls-\kappa g-KD_z\le d+4\log_2 n\quad(z\ne0), \tag{4}
$$
failure has probability at most $\exp(-n^4/2)$. These deterministic inequalities select the remaining lists, without conditioning on a failure of any preliminary test.

Let $S$ be the teams containing exactly one listed main player. Then $|S|\ge n-h-g-2E$ and $D_z(S)\ge D_z-2E$. For large $n$, $2E<\lambda n$ by (4). If $g\le\lambda n$, the second inequality and $e+Ls\ge L(n-h-g)$ imply $D_z>2\lambda n$, hence $D_z(S)>\lambda n$ for every nonzero direction. In particular these vectors span $V$.

## Main tests and the two translations

Now condition on the complete team reserve versus main array satisfying the high probability event. Retain only unoccupied teams beating all listed team reserves $P$. For a candidate in a tag on retained team $i$, denote the success event for label $x$ by $E_x$. Write $f_i$ for the number of listed main tags with two distinct projected values $v_i^T y$ among their listed players, and $p_{iu}$ for the main win probability against each listed hyperplane reserve $u$. Its success probability is
$$
 p_i=2^{-n+|P|+e-2f_i}[2(1-p)]^g\prod_{u}(2p_{iu}).
$$
A single projection needs one favourable entry, and two projections need two equal favourable entries of probability $1/8$.

Declare a team in $S$ active when its table against this candidate tag is nonconstant. Given $E_x$, these activations are independent with probability $3/4$. The common cutoff $Q$ requiring at least $3|S|/4-n^{3/4}$ activations has conditional probability $1-o(1)$ by Hoeffding, uniformly. A second winner $x+z$ must have $z$ perpendicular to all active vectors and win fresh choices against the $b_z=\#\{u\in U:A_u z\ne0\}$ separating guards. Consequently
$$
 \sum_{z\ne0}\Pr(Q\cap E_{x+z}\mid E_x)
       \le T=\sum_{z\ne0}W_z(S)2^{-J b_z}.
$$
For $g\le\lambda n$ the exceptional terms in (2) contribute at most $2^l4^{-\lambda n}$, and the rest at most $H2^{-3|S|/4+.03n}=2^{-\Omega(n)}$ since $|S|\ge(1-3\lambda)n$. For $g>\lambda n$, bound the exceptions of (3) by one each. Every other term includes the guard factor $2^{-J(g-r)}$, including the exceptions in (2). Thus
$$
            T\le 2^r+2^{-J(g-r)}(2^l+H2^{-3|S|/4+.03n})\le 2^{o(n)}.
$$
Here $c<\lambda/4$, $J>.99$, $|S|\ge n-g-2\lambda n$ and $a<A<.59$.

By Cauchy–Schwarz applied to $\mathbf1_Q\sum_x\mathbf1_{E_x}$ the probability of a successful tag is at least $(1-o(1))Hp_i/(1+T)$. The mean over retained teams of $e-2f_i$ is at least $-o(1)$. Only tags listed twice can contribute negatively and each has two projections for a fraction $1/2+O(n^{-2})$ of retained teams. Each hyperplane reserve contributes nonnegative mean $\log_2(2p_{iu})$ by the choice of $\alpha,\beta$ and the same balance. The retained team count $(1+o(1))m2^{-|P|}$ cancels $2^{|P|}$ in $p_i$. Distinct candidate tags use independent random choices under this conditioning. Arithmetic-geometric mean bounds the probability of no main success by
$$
              \exp\left(-(C-o(1))n^2\frac{[2(1-p)]^g}{1+T}\right).
$$
For $g>\sqrt n$ the fraction tends to infinity uniformly by the two ranges just proved, so summing over $M^n$ lists costs $o(1)$.

For $g\le\sqrt n$ the bound is at most $\exp(-(C-o(1))n^2)$. Translate listed main labels $y$ on team $j$ by $Wv_j$, where $W$ is any binary $d$ by $d$ matrix with $A_u W^T=0$ for every listed guard, equivalently $W A_u^T=0$. Match main candidate labels $x$ on team $i$ by adding $W^Tv_i$. For every main candidate tested, the changes cancel in its table indices against listed main players, preserve its guard indices against listed guards and leave its games against listed reserves unchanged. No invariance of preliminary test outcomes is required. The retained teams and preliminary inequalities do not change. Failure of the main tests is constant on each orbit. The spanning conclusion implies trivial stabilizer of an ordered list. There are at least $2^{d^2-gkd}=2^{d^2-o(n^2)}$ matrices, so the union bound over orbits has logarithm at most $((1-a^2)\ln 2-C+o(1))n^2$. Adding the earlier error probabilities proves (1) on letting $a$ increase to $A$.

## Checks

Run `make whole` with Python 3.10+ for [the program](whole.py) and [output](whole.txt). The numerical comparisons use rational intervals. The finite examples test the estimates and the translation action separately from the asymptotic proof.

OpenAI Codex (GPT-6) developed and drafted this argument under the submitter's direction.
