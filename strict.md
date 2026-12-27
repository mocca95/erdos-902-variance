# A strict gap above the binary rank ratio 3/2

Tony Montero Canete · 27 December 2026 · [Erdős problem 902](https://erdosproblemaday.com/problem/902)

Use the notation of [the order argument](order.md). For any sequence of tournaments with $S_n$ as $n$ tends to infinity, and **every** sequence of orders and diagonals,
$$
 \liminf \operatorname{rank}(H)/n>3/2 .
$$
We will also use the proofs of the two lemmas and the bipartite theorem in [the parallel translate argument](parallel.md).

Suppose otherwise. By the order argument we may pass to a subsequence with $d=(3/2+o(1))n$. Write $u_y=(v_y,0)$ and $\ell'_x(v,e)=\ell_x(v)+e$ as before. Here is a useful property of a subspace $W\subset\mathbb F_2^{d+1}$. For **any** request of $O(\log n)$ vectors in $W$, one can choose $o(n)$ actual targets such that every candidate beating them annihilates all requested vectors under $\ell'_x$. Bounds are uniform in the requests, with any fixed implied constant in the number of requests. Call this property (P).

The space $W$ obtained by the two intervals in the order argument has (P), by (3) and (4) there. Its dimension is at least $n-o(n)$. Conversely for any space with (P), the short list and the detection argument there give
$$
 n< 2(d+1-\dim W)+3+o(n)
$$
by using (P) for the detecting combinations. Therefore $\dim W=n+o(n)$ for the chosen space.

## Projecting the targets

We claim that the images of all the $u_y$ modulo $W$ take only $2^{o(n)}$ values. Otherwise on a subsequence the number is at least $2^{\epsilon n}$ for fixed $\epsilon>0$. Use the construction of (4) in the order argument for the set of these distinct images in the quotient. Its ambient dimension is $O(n)$ and the argument for the minimizing subset uses only this condition and the logarithm of the number of distinct images. We get a minimizing set $A'$ of rank $R'\ge\epsilon n-o(n)$ in the quotient. Any subset of at least one third of $A'$ has some $k$-fold sumset, $k\le\sqrt n$, of log size at least $R'-o(n)$.

Choose representatives, cut again in two, and use in the quotient, for each interval, the images of $(v_y,c_I)$ from the opposite half as the new external set. Each of the two sets differs from its unshifted version by at most a fixed translation, so the sumset sizes do not change. Both spans lie in the same space of dimension at most $R'+1$, obtained by adding the image of $(0,1)$ to the span of $A'$. The intersection of the two spans has dimension at least $R'-o(n)$.

Its full inverse image in the original space still has (P). Indeed, for each interval express the images of the requested vectors via (3) using $o(n)$ representatives. Each requested vector minus its expression in the original space lies in $W$. Apply (P) to the resulting two lists of differences together. A candidate in either interval then annihilates every requested vector. This contradicts the dimension upper bound, proving the claim.

## Short lists covering intervals

Color a vertex $y$ by the image of $u_y$ modulo $W$. Make each first and last position of each color a singleton interval. Also use as intervals the nonempty gaps between these singletons. There are $2^{o(n)}$ intervals. Every nonsingleton gap lies strictly between two vertices $a,b$ of the same color. For instance take the extreme occurrences of any color represented in the gap.

We show that the union of **any $o(n)$ intervals** can be hit by $o(n)$ rows, where to hit a column means to beat its player. Select any singleton intervals in the requested collection directly as targets. For every other requested interval choose a pair $a<b$ as above and use both endpoints as targets. Each vector $u_a+u_b$ belongs to $W$. Any player $x$ of the requested union outside these targets, if it beats all the endpoints, evaluates these vectors to $\mathbf1_{\{a<x\}}+\mathbf1_{\{b<x\}}$ under $\ell'_x$. This pattern is nonzero and takes at most twice the number of pairs plus one different values. By the same random detection argument, $O(\log n)$ combinations of the vectors suffice to detect all realized nonzero patterns. Apply (P) to these combinations. No vertex of the union can beat the resulting list of $o(n)$ targets together with the initial targets. Every vertex of the union off the list is thus beaten by a member of the list. Add one player beating every member of the list, which exists by $S_n$ and padding. This handles the diagonal and proves the assertion.

## Parallel classes outside the current interval

Use the tournament adjacency matrix, with one for a win and zero on the diagonal. It has both bipartite properties by $S_n$. Partition its columns into classes by interval and color. Within each class pick a reference vertex $y_0$. Write the differences $u_y+u_{y_0}\in W$ in a fixed basis of $W$, with coordinate vectors $z$. On every row $x$ outside the interval containing the class the entry is
$$
 r_i(x)+a(x)\cdot z
$$
for class $i$, because the order comparison is constant across the class. Here $a(x)$ is the restriction to $W$ of the linear form $(v,e)\mapsto \ell_x(v)$. Set $r_i(x)$ arbitrarily for classes inside the row's interval. The parameter dimension is $k=\dim W=n+o(n)$.

We may have very many repetitions of a column label. But the number $L$ of distinct original labels $v_y$ is at most $2^{\dim W}$ times the number of colors. By (2) in the order argument it follows that $L=2^{n+o(n)}$. There are also $L$ different rows of $H$ by symmetry. Throughout this note $L$ counts labels. The fixed list length limit denoted by $L$ in Lemma 1 of the parallel proof is separately taken to be two or six. It suffices to use these counts in place of the counts of vertices, as detailed below.

## Applying the parallel translate argument

The following applications of Lemma 1 use the adjustments in the final section, including the control of repetitions.

1. In Lemma 1 of that proof use the indicated classes for lists hitting whole classes. For the optional individual indicators use **intervals** instead of classes. This change is valid since at most $8/\epsilon$ individual indicators have mixture weight greater than $\epsilon/8$, and each interval can be hit by $o(n)$ rows. Thus the law gives maximum interval mass $o(1)$. Two rows with equal coefficient outside their respective exceptional intervals disagree only on whole classes hit by the pair. Hence the representative argument gives $|\{a(x)\}|\ge 2^{n-o(n)}$, exactly as in (1) of the parallel proof.
2. Reserve the $o(n)$ rows $H_0$ supplied by the short representation argument in that proof for the span of the $a(x)$. Delete the columns hit by $H_0$ and all intervals containing a reserved row. The additional deletions are hit by $o(n)$ rows in total by the preceding section. The remaining matrix therefore still cannot be hit by $n-o(n)$ rows for the corresponding reduced budget. The property for lists of $n$ columns is inherited.
3. Apply the same modified Lemma 1 with lists of length at most six. All reserved rows now have the affine form everywhere. In the linearity tests omit the intervals of the at most six unreserved rows, of total mass $o(1)$. Since each remaining failed class is hit entirely, (2)–(4) of the parallel proof follow with the same $o(1)$ errors and with a row's interval counted as exceptional for it.
4. For the atom bound in the second use of Lemma 1 use original labels $v_y$, allowing repeats of the same column label. The modification is given just below. In passing to the dual of the coefficient span at most $2^{k-q}=2^{o(n)}$ different labels in one class collapse to a single value, where $q$ is the dimension of that span. After summing weights for each value Lemma 2 applies, since the total number of classes is $2^{o(n)}$. Restore the conditional proportions of the original columns within each collapsed pair of class and value after restriction. The restriction and the final sampling argument of the parallel proof give the contradiction, just as there. In particular every interval has mass $o(1)$ after restriction because the sum of absolute changes in class masses is $o(1)$.

## Accounting for repetitions in both applications

In the minimax game at the start of Lemma 1, use the minimizing column law, also when some columns have already been deleted. If $v$ is the value of the game then
$$
 1\le L(v^n+nv^{n-1})
$$
by moving the winning row as in (2) of the order proof. Thus $v\ge1/2-o(1)$ as needed.

In type 3 of Lemma 1 take the indicator of a union of at most $2^{(1-\alpha)n}$ original labels, including all their surviving occurrences. The set $B$ of the minimax proof then uses at most $4\epsilon^{-1}2^{(1-\alpha)n}$ labels. The final independent draws according to the row strategy still suffice on $B$. To see this, write $b'$ for their count and let $p\le1/2+o(1)$ bound the miss probability on each remaining column in one draw. For a fixed label, the probability of missing at least one of its occurrences with all $b'$ draws is at most
$$
 p^{b'}+2b'p^{b'-1}.
$$
If the missed occurrence equals a drawn row, specify that index and condition on the row there. The others must miss its column. Otherwise, as in (2) of the order proof, move the missed occurrence to the first surviving occurrence after the last preceding drawn row, or to the first surviving occurrence if there was no preceding row. The entries of all drawn rows stay the same because the column label and each order comparison are unchanged. Conditioning on the one specified preceding row when needed gives the other terms. This polynomial factor leaves the union bound unchanged. Finally remove the heaviest labels instead of the heaviest atoms as in Lemma 1. This gives mass at most $2^{-n+o(n)}$ per label.

For columns outside $B$ we detail the union bound of Lemma 1. First remove the columns hit by the deterministically chosen rows. The remaining random choices are independent blocks, one block per list from a type 1 distribution and one per final independent draw. Each block contains at most six rows. For each fixed label outside $B$ use the same preceding-row argument, now on the occurrences remaining after the deterministic removals. When specifying a row, reveal its whole block. The missed column is then specified if it exists. All the other blocks must miss this column. The probability bound from the tangent inequality in Lemma 1 still applies to these independent blocks with a constant multiplier. Indeed omitting one list of length $s$ removes from the upper estimate on the logarithm of the probability a term
$$
 -s\ln 2-2^s(p_s(y)-(1-2^{-s})),
$$
bounded below by $-s\ln2-2^s$. Omitting one final draw changes the exponent by at most a constant when using the upper bound $1/2+o(1)$ for its miss probability. Thus the union bound over labels and choices of the preceding or coincident row is at most
$$
 (1+2n)L\,2^{-n+o(n)}\exp(-N\epsilon/2+O(1))=o(1)
$$
for fixed $\epsilon,\alpha$ and $N=\lfloor\alpha n\rfloor$. This justifies letting them decrease sufficiently slowly in both applications.

Finally, in both sampling arguments on rows in the proof for parallel translates, group the rows by the pair consisting of their row word of $H$ and their interval. There are at most $2^{n+o(n)}$ groups. Rows in one group have identical linear forms because the original labels span, and agree everywhere outside their interval since the order comparison is constant there. In the first sampling argument take the entire interval of the group and the interval of its coefficient representative as exceptional, together with the other classes of disagreement. In the last argument include the group's interval in the exceptional classes of the corresponding row. The exceptional mass is $o(1)$ uniformly, so the two union bounds over row groups suffice and complete the proof.
