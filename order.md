# The binary rank of changes from a total order

Tony Montero Canete · 27 December 2026 · [Erdős problem 902](https://erdosproblemaday.com/problem/902)

A tournament on $M\ge n$ vertices has property $S_n$ if every $n$ vertices have a common predecessor. Write $f(n)$ for the minimum possible order. Fix **any** total order on the vertices. Begin with all earlier players beating all later players. Let $H$ be the symmetric binary matrix with an off-diagonal one exactly for a game reversed from that order. Choose its diagonal arbitrarily. All ranks in this note are over the binary field.

**Theorem.** If the tournament has $S_n$, then
$$
 \operatorname{rank} H\ \ge\ (3/2-o(1)) n
$$
uniformly in $M$, the order and the diagonal.

Let $d$ be the rank. Choose column labels $v_y\in\mathbb F_2^d$ and linear forms $\ell_x$ with $H_{xy}=\ell_x(v_y)$. We can use coordinates in a basis of the column space. For $x\ne y$, player $x$ beats player $y$ exactly when
$$
 \ell_x(v_y)=\mathbf1_{\{y<x\}}. \tag{1}
$$
This formulation uses the fact that a player cannot beat itself separately, with no restriction on $H_{xx}$.

## The number of different labels

Let $L$ be the number of distinct columns, also the number of distinct rows by symmetry. Then
$$
 L\ge \frac{2^n}{1+2n}. \tag{2}
$$
Indeed, the skew sign game with ties zero has value zero by minimax and symmetry. Thus there is a probability law $\mu$ on the vertices such that $\mu(O_x)\le1/2$ for the set $O_x$ beaten by any $x$. Draw $n$ targets independently with this law. With the rows of $H$ held fixed at one particular word, the targets beaten by a candidate with that row depend only on its position. If the candidate exists, either every sampled target is later than the candidate or there is a last sampled target preceding it. In the first case move to the earliest candidate of that row. In the second case specify the index of the last target in the order before the candidate, breaking ties arbitrarily, and move to the first vertex of that row strictly after the indicated target, chosen from that target alone. No sampled target lies between the old and new candidates or equals either, so (1) is preserved. The first event has probability at most $2^{-n}$. For each of the $n$ possible indices in the second event, condition just on that sampled vertex. The new candidate is then specified if it exists. The other $n-1$ independent targets must be beaten, at cost at most $2^{1-n}$. Summing over rows proves (2), since padding guarantees a winner for every draw.

## Short joint certificates from sumsets

For a nonempty binary vector set $E$ write $kE$ for its sumset with $k$ terms, allowing repetitions. Suppose $E$ spans a space of dimension $r$. Any $q$ requested elements of that space lie together in the span of at most
$$
 r-\log_2|kE|+2k q\log_2(r+1) \tag{3}
$$
members of $E$. Process the requests successively in the quotient by the span of the elements already selected, retaining the image of $E$. Choose a shortest expression of the current request as a sum of $a$ members of that image. They are independent. In projecting out their span the dimension drops by $a$. Each fibre on the current $k$-fold sumset has size at most $(r+1)^{2k}$. Indeed fix one representative in a fibre. Its difference from any other is a sum of at most $2k$ of the $a$ selected elements. A longer sum could be replaced in the shortest expression by the two representatives, together using just $2k$ elements of the current image. Count the subsets of size at most $2k$ by padding a list with zeros. Thus the current dimension minus the logarithm of the current sumset size drops by at least $a-2k\log_2(r+1)$ and ends nonnegative. Lifting all selections proves (3).

## A large set whose halves have large sumsets

Assume $d\le 2n$, since otherwise the theorem is immediate. Write $\lambda=\sqrt{\log_2 n}$. Among nonempty subsets of the distinct column labels choose $A$ minimizing
$$
 \dim\operatorname{span} A-\lambda\log_2|A|.
$$
Write $R=\dim\operatorname{span} A$. Comparing with the full set and using (2) gives
$$
 R\ge \log_2|A|\ge\log_2 L-d/\lambda\ge n-O(n/\lambda).
$$
For any $B\subseteq A$ with $|B|\ge |A|/3$ we claim that for some $1\le k\le\sqrt n$,
$$
 \log_2 |kB|\ge R-O(n/\lambda). \tag{4}
$$
Indeed, the logarithms of $|2^j B|$ are nondecreasing and at most $2n$. Among the first $\lfloor(\log_2 n)/2\rfloor$ doublings there is a step with $|kB+kB|\le K|kB|$, $\log_2 K=O(n/\log n)$. The [polynomial Freiman–Ruzsa theorem of Gowers, Green, Manners and Tao](https://arxiv.org/abs/2311.05762) covers $kB$ by $(2K)^{O(1)}$ translates of a subspace of cardinality at most $|kB|$. Since $kB$ contains a translate of $B$, some subset $B'\subseteq B$ of size at least $|B|/(2K)^{O(1)}$ is in one coset of this subspace. Minimality of $A$ implies
$$
 R-\lambda\log_2(|A|/|B'|)\le\dim\operatorname{span} B'\le 1+\log_2|kB|.
$$
This gives (4).

## Short lists for affine patterns

In a finite ordered interval $I$ let $D$ be a nonempty affine subspace of binary words indexed by $I$, of dimension at most $h$. Then a set $J$ of at most $2h+3$ positions suffices to ensure that for every $x\in I\setminus J$ the pattern $(\mathbf1_{\{y<x\}})_{y\in J}$ is not in the restriction of $D$ to $J$.

Take an inclusion-minimal such set $J$, which exists by starting with all positions. Number its $m$ elements in order. Let $t_j$ be the word which is one on the first $j$ positions in $J$ and zero afterwards, and $e_j=t_j+t_{j-1}$. On deleting position $j$, the property fails at some $x$ outside the remaining positions. Therefore $D|_J$ contains a word $t_k+e_j$ for some $k\in\{0,\ldots,m\}$. Indeed if $x$ was already outside $J$, the prescribed word on $J$ was forbidden so the new witness must differ precisely at $j$. If $x$ is position $j$ itself, the witness is $t_{j-1}$ or $t_j$, each obtained from the other by flipping $e_j$.

In the quotient of $\mathbb F_2^m$ by the **linear span** of $D|_J$, denote the image of $t_i$ by $z_i$. Then $z_0=0$ and for every $j$ the sum $z_j+z_{j-1}$ occurs somewhere in the list. Scan $z_0,\ldots,z_m$ and mark a position whenever the dimension of the span increases. Match each marked $j$ to an unmarked position as follows.

* If $z_{j-1}=0$, use $j-1$.
* Otherwise use any occurrence of $z_j+z_{j-1}$. It must be later than $j$ because the sum is outside the earlier span and differs from $z_j$. This occurrence is unmarked.

These matches are all distinct. Those of the second kind are nonzero and the earliest span containing the matched vector is precisely the span through position $j$. Since the $t_i$ span the entire space, the quotient has dimension at least $m-h-1$ and at most $(m+1)/2$. This gives $m\le 2h+3$.

## Using one list for the entire tournament

Choose one representative vertex per label in $A$. Cut the order into a left and a right interval with the numbers of representatives differing by at most one. For each interval $I$ define
$$
 E_I=\{(v_y,c_I):y\text{ is a representative outside }I\},\qquad
 W_I=\operatorname{span}E_I,
$$
where $c_I=0$ on the left interval and $c_I=1$ on the right. Thus (1) requires a candidate $x\in I$ beating such an outside target to have $\ell'_x(v_y,c_I)=0$, for $\ell'_x(v,e)=\ell_x(v)+e$.

By (4), for some $k_I\le\sqrt n$,
$$
 \log_2|k_I E_I|\ge R-O(n/\lambda).
$$
Indeed the projection onto the original coordinates gives the sumset in (4). Both $W_I$ are inside the same space $\operatorname{span}(A)\times\mathbb F_2$ of dimension $R+1$. Thus their intersection $W$ has dimension at least $R-O(n/\lambda)$.

Put $u_y=(v_y,0)$ for every vertex $y$. Let $D$ be the space of all words $(\ell(u_y))_y$ as $\ell$ ranges over every linear functional vanishing on $W$. Its dimension is at most
$$
 h=d+1-\dim W\le d-n+O(n/\lambda).
$$
Apply the short list argument to **all** vertices in order. Take $J$ with $|J|\le 2h+3$ such that no required pattern $(\mathbf1_{\{y<x\}})_{y\in J}$ for $x\notin J$ belongs to $D|_J$.

We consider only patterns realized by some $x\notin J$, ignoring empty gaps. There are at most $|J|+1$ required patterns, depending only on the cut in $J$. A uniformly random coefficient vector in $(D|_J)^\perp$ has dot product one with any fixed such word with probability $1/2$. Consequently $q=\lceil\log_2(|J|+2)\rceil$ coefficient vectors can be chosen to detect all the possible words, since $(|J|+1)2^{-q}<1$.

For each selected vector $b$ the sum $\sum_{y\in J}b_y u_y$ belongs to $W$, by the definition of $D$ and double annihilation. For **each** of the two intervals $I$, these same $q$ sums belong to $W_I$, so by (3) they lie in the span of at most
$$
 \dim W_I-\log_2|k_I E_I|+2 k_I q\log_2(d+2)
 =O(n/\lambda+\sqrt n(\log n)^2)=O(n/\lambda)
$$
members of $E_I$. Add the corresponding outside representatives to our list of targets. Any candidate $x\in I$ beating them must evaluate every selected sum to zero under $\ell'_x$. If it also beat $J$, at least one of the sums would evaluate to one by the detection property.

Thus the combined list has no common predecessor. By $S_n$ and padding,
$$
 n< 2(d-n)+O(n/\sqrt{\log n}),
$$
proving the theorem. This controls representations by changes from a total order. The rank may be much larger than $n$ in an unrestricted tournament, so the order of growth of $f(n)$ remains open.

## Finite checks and extension

The [finite checks](order.py) cover all affine subspaces of binary words through length six, joint certificates for 540 examples, and the two-interval test on all symmetric binary matrices of orders two through five. In the last test the cut is at the midpoint and the whole column is the label. This checks the external witnesses using actual columns, unrelated to the asymptotic size estimates. Run `make order` for [the recorded output](order.txt).

The [strict gap argument](strict.md) further rules out sequences with rank $(3/2+o(1))n$.
