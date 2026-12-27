# Parallel translates in bipartite and ordinary Schütte tournaments

Tony Montero Canete · 27 December 2026 · Research note for Erdős problem 902

A binary matrix has the two $S_n$ properties if every list of at most $n$ columns has a common row of ones and every list of at most $n$ rows has a common column of zeros. Say that a row hits a column when the entry is one. All dimensions below are binary and logarithms are to base two unless written $\ln$.

**Bipartite theorem.** Suppose a sequence of matrices has both $S_n$ properties, with at most $2^{n+o(n)}$ rows and at most $2^{n+o(n)}$ columns. If the columns lie in $m$ translates of one subspace of dimension $k\le n+o(n)$, then
$$
 \liminf_{n\to\infty}\frac{\log m}{n}>0.
$$
The translates may be arbitrarily incomplete.

In particular, reducing the dimension of complete parallel teams to $n-\lceil\log n\rceil$ and increasing the number of teams to $O(n^2)$ cannot give an example of order $O(n2^n)$ even in the bipartite problem. The [earlier bound](obstructions.tex) for complete translates was $\Omega(n^2)$, with $\Omega(n\log n)$ for arbitrary subsets when $k=n+O(\log n)$. The theorem here does not concern affine comparisons whose linear part can depend on the target team.

**Ordinary theorem.** In this note an ordinary $S_n$ tournament has at least $n$ players and every $n$ players have a common predecessor. Let such a tournament have $m=2^{o(n)}$ teams of all $2^k$ binary labels. Suppose a row player $a$ beats a target $(i,z)$ on a different team exactly when
$$
 r_i(a)+u(a)\cdot z=1
$$
over $\mathbb F_2$, with $u(a)$ independent of the target team. The tournaments inside the teams are arbitrary. If $2^k=o(n2^n)$, then
$$
 M=m2^k=\Omega(n^2 2^n).
$$
In particular this rules out order $O(n2^n)$ when $m$ tends to infinity subexponentially. The bound is for this comparison rule. It does not cover arbitrary separately affine rules.

We prove the bipartite theorem first. We work on a putative subsequence with $\log m=o(n)$. Drop duplicate columns, assigning any overlaps to a single translate. The entries have the form
$$
 M(a,(i,z))=r_i(a)+u(a)\cdot z,\qquad z\in Z_i\subseteq\mathbb F_2^k.
$$
We can replace the vector space of row coefficients by $V=\langle u(a)\rangle$ of dimension $q\le k$, and project each $z$ to $V^*$. Labels within a class remain distinct, since duplicate columns have been removed. We keep the same notation for the projected labels. A class consists of the columns with a common $i$.

## A distribution testing individual rows, lists and whole classes

The following lemma does not use the algebraic form of the matrix. It applies also after selecting $o(n)$ rows and keeping only the columns they have not hit. The remaining matrix then still has the property for lists of $n$ columns, and no $n-o(n)$ rows can hit it all, with the budget reduced by the number already selected.

**Lemma 1.** Suppose there are at most $2^{n+o(n)}$ rows and at most $2^{n+o(n)}$ columns, every $n$ columns (with repeats) have a common row of ones and no list of $n-o(n)$ rows hits all columns. Partition the columns into $m=2^{o(n)}$ classes. For any fixed $L$ there is a distribution $\pi$ on columns such that
* the largest atom is at most $2^{-n+o(n)}$,
* for every list of $s\le L$ rows the mass hit is at most $1-2^{-s}+o(1)$,
* for every such list, classes hit in their entirety have total mass $o(1)$.

All errors are uniform in the lists. If each individual class can be hit entirely using $o(n)$ rows, uniformly in the class, one can also require the maximum class mass to be $o(1)$.

**Proof.** Write $b=n-o(n)$ for the integer budget of rows. There is a row strategy hitting every column with probability at least $1/2-o(1)$. Indeed, let $v$ be the value of the matrix game with the row player maximizing. Sampling $n$ independent columns from a minimizing strategy and using the first property gives $1\le (\#\text{rows})v^n$. Use minimax.

Fix $0<\epsilon<1/10$ and $0<\alpha<1/4$. Seek a column law for which the expected values of all the following functions are at most $\epsilon$.

1. For each list of $1\le s\le L$ rows, the indicator of being hit minus $1-2^{-s}$.
2. For each such list, the indicator that one's class is entirely hit.
3. For each set of at most $2^{(1-\alpha)n}$ columns, its indicator.

For the optional requirement include in type 2 also the indicator of each individual class.

If no law exists, minimax gives a mixture of these functions with value greater than $\epsilon$ on each column. The third type contributes more than $\epsilon/4$ on a set $B$ of at most $4\epsilon^{-1}2^{(1-\alpha)n}$ columns, by summing its contributions. The second type contributes more than $\epsilon/4$ only on a collection of whole classes. All those classes can be hit using $o(n)$ rows. At most $8/\epsilon$ classes receive contribution over $\epsilon/8$ from their individual indicators. Hit each separately, if present. For the other classes under consideration take $\lceil 8\epsilon^{-1}\ln(2m)\rceil$ independent samples from the mixture and keep just the lists from the second type. Each such class has probability at most $1/(2m)$ of escaping. Fix a successful choice, of cost $D=o(n)$.

Let $\lambda_s$ be the mixture mass of functions of the first type of length $s$ and $p_s(y)$ their conditional probability of hitting column $y$. Omit terms of zero mass. Outside $B$ and the classes just treated we have
$$
 \sum_s\lambda_s\big(p_s(y)-(1-2^{-s})\big)>\epsilon/2.
$$
Put $N=\lfloor\alpha n\rfloor$. For each $s$ independently take $N_s=\lceil N\lambda_s2^{-s}\rceil$ lists from its conditional law. The cost $K=\sum_s sN_s$ satisfies $K\le N/2+O_L(1)$ since $s2^{-s}\le1/2$. By the tangent inequality for the natural logarithm the probability of missing a column as above is at most
$$
 \prod_s(1-p_s(y))^{N_s}
 \le 2^{-K}\exp\!\left(-\sum_s N_s2^s(p_s(y)-(1-2^{-s}))\right)
 \le 2^{-K}\exp(-N\epsilon/2+O_L(1)).
$$
Spend the remaining $b-D-K$ rows independently according to the initial row strategy. These rows alone miss any given column with probability at most $2^{-n+K+o(n)}$, so the expected number missed in $B$ is $o(1)$. For the other columns the extra exponential saving gives the same conclusion after summing over at most $2^{n+o(n)}$ columns. This contradicts the budget.

Letting $\epsilon,\alpha$ tend to zero sufficiently slowly gives a law with the desired errors. Remove its $\lfloor2^{(1-\alpha)n}\rfloor$ largest atoms, of total mass at most $\epsilon$, and condition on the rest. The surviving atoms have the required bound and the other inequalities change by $o(1)$. This proves the lemma.

## Reducing to almost linear rows with a common choice of origins

First apply Lemma 1 with $L=2$. If two rows have the same $u$, their disagreement is a union of classes entirely hit by the pair. Thus each row differs on mass $o(1)$ from a fixed representative for its $u$. Put $U=\{u(a)\}$. Then
$$
 \log|U|\ge n-o(n).                                                     \tag{1}
$$
In fact, draw $n$ columns independently. For any fixed $\delta>0$ the probability of more than $\delta n$ disagreements with the representative at any row is at most
$$
 2^{n+o(n)} 2^n o(1)^{\delta n}=o(1).
$$
A common row of ones exists, so with probability $1-o(1)$ some representative hits at least $(1-\delta)n$ draws. Each hits a draw with probability at most $1/2+o(1)$. A union bound over representatives and choices of $\lceil(1-\delta)n\rceil$ positions gives (1) on letting $\delta\downarrow0$.

There is a fixed list $H$ of $o(n)$ rows such that every element of $V$ is a sum of coefficients from $H$ and at most two other row coefficients. To see this, if a vector has shortest representation by $d\ge3$ members of $U$, they are independent. In each coset of their span two members of $U$ differ in at most two of the $d$ coordinates, since otherwise one could shorten the representation. A binary set of diameter two in $d\ge3$ coordinates has at most $d+1$ points. Translate one point to zero. The pairs in the remaining supports form a star or a triangle, and any singleton belongs to every pair, giving the bound also for zero or one pair. Reserve the $d$ rows and quotient by their coefficient span. The dimension minus the logarithm of the image size drops by at least $d-\log(d+1)\ge d/3$. Iteration costs at most $3(q-\log|U|)=o(n)$ rows, and lifting the representations proves the assertion.

Fix a row list $P(x)$ of this form for every $x\in V$. Keep only columns not hit by $H$ and apply Lemma 1 again, now with $L=6$. Denote the new law by $\pi$ and its index masses by $\pi_i$. Define
$$
 g_i(x)=\sum_{a\in P(x)}r_i(a)\quad\text{in }\mathbb F_2.
$$
For each $x,y\in V$ the classes on which $g_i(x)+g_i(y)\ne g_i(x+y)$ have total mass $o(1)$. Indeed the three lists have zero total coefficient and use at most six rows outside $H$. Their entry sum is one on each such class, and all entries of $H$ are zero on the retained columns.

Consequently there are $z_i\in V^*$ with
$$
 \sum_i\pi_i\Pr_{x\in V}\big(g_i(x)\ne x\cdot z_i\big)=o(1).          \tag{2}
$$
For completeness put $p=(-1)^{g_i}$ and let $e_i$ be the failure probability in the previous test at uniform independent $x,y$. The binary Fourier identity
$1-2e_i=\sum_\xi\widehat p(\xi)^3\le\max_\xi\widehat p(\xi)$
uses Parseval. The maximizing character gives disagreement at most $e_i$, proving (2) by averaging.

For any row $a$, compare it with $P(x)$ and $P(x+u(a))$. Their summed coefficient is zero and at most five rows outside $H$ occur. Thus the mass of classes with
$r_i(a)+g_i(x)+g_i(x+u(a))=1$ is $o(1)$ uniformly in $a,x$. Averaging over $x$ and using (2) gives
$$
 \sup_a\sum_{i:\,r_i(a)\ne u(a)\cdot z_i}\pi_i=o(1).                 \tag{3}
$$
Write $d=z+z_i$ for each column. Its entry in row $a$ is $u(a)\cdot d+\delta_i(a)$ with $\delta_i(a)=r_i(a)+u(a)\cdot z_i$. The representation $P(w)$ now shows that
$$
 \Pr_{\pi}(w\cdot d=1)\le3/4+o(1)\qquad (w\in V).                  \tag{4}
$$
For each fixed $w$, use the linearity test at $w,x$ and average over uniform $x$. By (2), outside classes of total mass $o(1)$ we have $g_i(w)=w\cdot z_i$. Thus $w\cdot d$ equals the entry sum on $P(w)$ outside mass $o(1)$. A one requires a hit by its at most two unreserved rows, proving (4) by Lemma 1.

## Restricting to few dimensions without introducing a large bias

The next lemma uses the atom bound. A law supported on a small number of vectors need not behave this way.

**Lemma 2.** Suppose $(i,d)$ is distributed as above, with $d\in V^*$, $q=n+o(n)$, each class using each $d$ at most once, $m=2^{o(n)}$ and every atom at most $2^{-n+o(n)}$. There is another law $\pi'$ supported on the original columns such that
* the $d$ in its support lie in a space of dimension $o(n)$,
* $\sum_i|\pi'_i-\pi_i|=o(1)$,
* if (4) holds, it also holds under $\pi'$.

**Proof.** Write $f_i(d)=2^q\pi(i,d)$ and $f=\sum_i f_i$, extending by zero. Then $\mathbb E f=1$ and $M=\max f\le2^{o(n)}$. Choose $h=o(n)$ tending to infinity so that $\log(mM)=o(h)$. Choose a uniform linear map $A:\mathbb F_2^h\to V^*$ and give each pair $(i,Ax)$ weight $2^{-h}f_i(Ax)$, summing over repetitions. The class masses before normalizing are $\mathbb E_x f_i(Ax)$. For nonzero distinct $x,y$ the images $Ax,Ay$ are independent uniform. Thus the sum over classes of expected absolute deviations from $\pi_i$ is at most
$$
 m M(2^{-h/2}+2^{-h})=o(1).
$$
Here the second summand accounts for $x=0$. In particular normalization preserves the second conclusion with high probability.

We next show, with high probability, that every Fourier coefficient of $f\circ A$ is at least $-1/2-o(1)$. The coefficients of $f$ have this lower bound by (4). Keep those of absolute value at least $2^{-h/10}$, at most $M 2^{h/5}$ of them by Parseval. With high probability their restrictions to $\mathbb F_2^h$ are distinct, by the pairwise collision bound $2^{-h}$. Thus the retained sum has the required lower bound on all its restricted coefficients.

Let $g$ be the remaining sum. Then $\sum_\xi\widehat g(\xi)^4\le M2^{-h/5}$, and $\|g\|_\infty\le M+M2^{h/10}$ by Cauchy–Schwarz on the retained coefficients. Now
$$
 \mathbb E_A\sum_\psi\widehat{g\circ A}(\psi)^4
 =\mathbb E_{A,x,y,z}g(Ax)g(Ay)g(Az)g(A(x+y+z))
 \le\sum_\xi\widehat g(\xi)^4+7\cdot2^{-h}\|g\|_\infty^4=o(1).
$$
Indeed, the three uniform vectors in $\mathbb F_2^h$ are linearly dependent with probability at most $7\cdot2^{-h}$. Otherwise their images are independent uniform and the fourth-moment Fourier identity applies on $V^*$. Hence every residual restricted coefficient is $o(1)$ in absolute value with high probability. Fix a simultaneous successful choice. Dividing by the total mass $1+o(1)$ and testing the characters $x\mapsto(-1)^{w\cdot Ax}$ proves the last conclusion.

## Contradiction

Apply Lemma 2 and draw $n$ independent columns from $\pi'$. For each row the probability that more than $n/10$ draws carry a nonzero $\delta_i(a)$ is at most $2^n o(1)^{n/10}$, by (3) and the class mass bound. With high probability this never happens on any row, by the row count. A common row of ones would then require a functional $w$ with $w\cdot d=1$ on at least $9n/10$ draws. There are only $2^{o(n)}$ different restrictions of such functionals to the support. Each has success probability at most $3/4+o(1)$ by (4) and Lemma 2. The binomial tail bound and a union bound show that no such functional exists with high probability. This proves the theorem.

## Ordinary tournaments with arbitrary internal games

Suppose along a subsequence that $M=o(n^2 2^n)$ and $2^k=o(n2^n)$. A list of rows **blocks** a team when every member loses to at least one of the listed rows. We prove that every team has an external blocking list of length $o(n)$, with at most one team needing more than two rows. This step adapts the [earlier affine team argument](teams.tex) to larger $m$ by using $M=m2^k$.

For distinct teams the comparison is affine in the target label, and by complementary outcomes it is affine in the row label as well. In particular as one varies the row label in a given team, the augmented coefficients of the equations requiring a member of the other team to beat that row form an affine space. Indeed each coefficient is obtained by evaluation at zero or by the difference of evaluations at zero and a basis vector. A contradictory sum of these equations compresses to at most two of them. An odd sum is another member of the affine space, and an even sum is a sum of two members. Thus either a member of the second team blocks the first or two members of the first block the second. This proves the assertion about all but one team.

Choose an integer $h\to\infty$ sufficiently slowly that
$$
 2^{2h}M=o(n^2 2^n),
$$
with $h=o(n)$. Put $\ell=\max(0,\lceil\log(m/n)+2h\rceil)$. Then
$$
 m2^{h-\ell}\le n2^{-h},\qquad 2^{k+\ell}=o(n2^n),\qquad \ell=o(n).
$$
For the middle bound use the size hypothesis on one team when $\ell=0$ and the choice of $h$ otherwise.

Suppose a team $T$ cannot be blocked by $p=\lceil 8n/h\rceil$ external rows. Collect whole external teams as long as each addition increases by at least $h$ the rank of the equations on $T$ requiring a win against all their members. There are at most $k/h$ additions. The equations are consistent even with one arbitrary further external equation, since a contradiction compresses within each collected team and would use at most $2k/h+1\le p$ rows.

On the nonempty affine solution space $F$ of the collected equations, each remaining team has fewer than $h$ independent linear parts. It therefore supplies at most $2^h$ distinct restricted equations, including both constants. Each equation is satisfied by at least half the points of $F$. For $\ell$ independent uniform points of $F$ the expected number of equations satisfied by none is at most $m2^{h-\ell}\le n2^{-h}$. Fix a choice with at most this many missed. One further member of $F$ can satisfy all the missed equations, since after compression a contradiction would use at most $2k/h+n2^{-h}\le p$ external rows.

The resulting $\ell+1$ points together beat all outsiders. All common predecessors of these points must lie in $T$. In an $S_n$ tournament a list of $t\le n-1$ players has at least $(n+1)2^{n-1-t}$ common predecessors. At $t=n-1$ a smaller collection could be beaten by one further target, and for earlier times append a maximum outdegree player among the current common predecessors to retain at most half. Hence $2^k\ge(n+1)2^{n-2-\ell}$, contradicting $2^{k+\ell}=o(n2^n)$. This proves the blocking assertion.

Use the zero-diagonal adjacency matrix, with one for a row victory. Every list of at most $n$ columns has a common row of ones and every list of at most $n$ rows has a common column of zeros by the same tournament property. We now specify the changes to the bipartite proof.

* In the first application of Lemma 1 use its optional requirement, which the blocking assertion permits. Two rows with equal coefficient can disagree on their own teams, of combined mass $o(1)$. Every other class on which they disagree is entirely hit by the pair. Thus (1) follows as before.
* Before the second application remove the columns hit by $H$ and also the **whole teams containing members of $H$**. The latter teams can be hit by at most $2|H|+p=o(n)$ more rows. The remaining matrix is therefore still admissible for Lemma 1. Again impose the optional requirement, since blockers still work for the remaining classes.
* Assign arbitrary constants $r_i(a)$ for a row on its own team when these symbols occur. Every reserved row now obeys the affine formula on all remaining columns. In a linearity test involving up to six unreserved rows, omit their own teams, of total mass $o(1)$. The other classes with a failed test are entirely hit, as before. The same omission for each list of at most five unreserved rows or at most two in the proof of (4) gives (2)–(4) unchanged. Count a row's own team among its exceptional classes in (3).
* Without deleting any duplicate columns, projection to $V^*$ gives at most $2^{k-q}=2^{o(n)}$ labels for each pair $(i,d)$ by (1). In Lemma 2 sum their weights before restricting, then restore their conditional proportions. The bound on $M$ in that lemma (the maximum density there) only gains a factor $2^{k-q}=2^{o(n)}$, so the proof still applies. The final union bound uses the exceptional classes just specified and proves the same contradiction.

This proves the ordinary theorem.

[Exact finite checks](parallel.py) with [recorded output](parallel.txt) test the linearity identity and the Fourier restriction calculations. They are separate from the proof.

**Scope.** These bounds concern the stated constructions. They neither construct a Schütte tournament of order $O(n2^n)$ nor improve the unrestricted lower bound. OpenAI Codex (GPT-6) developed and drafted this proof under the submitter's direction.
