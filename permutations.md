# Random relabellings within teams

Tony Montero Canete · 28 December 2026 · [Erdős problem 902](https://erdosproblemaday.com/problem/902)

A tournament has property $S_n$ if every set of $n$ players has a common predecessor, a player who beats them all. A dominating set of $n$ players witnesses failure of $S_n$. We give a one-sided bound on the probability of failure for a random construction. The [companion argument](sharper.md) gives stronger bounds when the games within teams are fixed in advance. These arguments leave the deterministic question unresolved.

## Model and conclusion

Fix $b,B>0$ and $0<\eta<1$. There are $bn\le m\le n^B$ teams with $H=2^d-1$ players each, where $d=n+O(\log n)$. For every team $i$, partition its opponents into classes of at most $(1-\eta)m$ teams each. Write $a_i(j)$ for the class containing $j$. For every pair $(i,a)$ of a team and one of its classes, draw a uniform bijection $p_{ia}$ from team $i$ to $\mathbb F_2^d\setminus\{0\}$. All these bijections are mutually independent.

For $x$ in team $i$ and $y$ in team $j\ne i$, put $a=a_i(j)$ and $a'=a_j(i)$. Player $x$ beats $y$ if
$$
p_{ia}(x)^T A_{ij} p_{ja'}(y)+u_{ij}^T p_{ia}(x)+u_{ji}^T p_{ja'}(y)=c_{ij}
$$
over $\mathbb F_2$. The classes, invertible binary matrices, binary vectors and constants are fixed in advance, with $A_{ji}=A_{ij}^T$ and $c_{ji}=1+c_{ij}$. The games within teams may be chosen after the bijections are drawn.

Put $D=\lceil 1/b\rceil+1$. If
$$
mH\le 2^{-D}\frac{\eta\ln 2}{100}\,n^2 2^n,
$$
then with probability at least $1-e^{-\Omega(n)}$ some set of $n$ players dominates every player outside it by games between teams alone. Even two independent labellings per team suffice for this conclusion when each team splits its opponents evenly into two classes, taking $\eta=1/2$.

## Targets and ranks

Choose counts $t_i\in\{\lfloor n/m\rfloor,\lceil n/m\rceil\}$ summing to $n$ so that
$$
k_{ia}=\sum_{j:\,a_i(j)=a}t_j\le (1-\eta/2)n
$$
for every $i,a$. Indeed, distribute the extra units uniformly without replacement. Each class total has mean at most $(1-\eta)n$. Its random part is hypergeometric with at most $n$ draws, so the upper tail at distance $\eta n/2$ is exponentially small. There are only polynomially many classes.

In each team discard the zero-weight classes, which impose no equations. Split the remaining classes into two groups of total weights $K,L$ each at least $\eta n/8$. The total weight is $n-t_i\ge n-D$. A single class of weight at least $\eta n/8$ leaves enough weight for the other group by the upper bound on $k_{ia}$. If there is no such class, add classes until their total first reaches $\eta n/8$.

A list $T$ consists of $t_i\le D$ targets in each team. A candidate in team $i$ is an external winner against $T$ if the candidate beats all targets outside team $i$. Expose the images of the targets under all their bijections. For each class $a$ of team $i$, the candidate label $z=p_{ia}(x)$ must satisfy one equation per target $y$ in an opposing team $j$ in that class. With $v=p_{j,a_j(i)}(y)$ this equation is
$$
z^T(A_{ij}v+u_{ij})=c_{ij}+u_{ji}^T v.
$$
Call the exposure good if the $k_{ia}$ coefficient vectors in every such system are linearly independent. For fixed $i$, the vectors from each source $j$ are sampled without replacement from $\mathbb F_2^d\setminus\{u_{ij}\}$, independently across sources. The conditional probability of hitting the previous span at each step is at most $2^{(1-\eta/2)n}/(H-D)$. A union bound gives a good exposure with probability at least $1-e^{-\Omega(n)}$.

For a pair of independently and uniformly chosen lists $T,T'$ chosen independently of the bijections, expose the union. Let $g_{ia}$ be the increase in rank in class $a$ of team $i$ on adjoining the second list of equations to the first. We claim that
$$
\Pr\left(\exists i:\ \sum_a g_{ia}<\eta n/4\right)
\le e^{-\eta(\ln 2)n^2/25}.
$$
Indeed, $|T\cap T'|\ge n/2$ has probability at most $2^n(D/(H-D))^{\lceil n/2\rceil}$. Otherwise at least $n/2-D$ new equations are added per team. Fix $i$ and expose their vectors after the first list, using only the required bijection at each source. While the total rank gain remains below $\eta n/4$, every current span has size at most $2^{(1-\eta/4)n}$. The conditional chance of the next vector belonging to that span is at most $2^{-\eta n/5}$ for large $n$. A total gain below $\eta n/4$ would require at least $n/4-D$ such occurrences. The union bound $m2^n2^{-(\eta n/5)(n/4-D)}$, together with the overlap estimate, proves the claim. This calculation requires no conditioning on goodness.

## Masks after exposure

Omit the exposed players as candidate winners in each team. For a single list this is exact. For a pair it gives an upper bound on the chance that both lists dominate externally. In the remaining universe of size $U=H-O(D)$ all bijections are uniform on the unused images and independent, also between teams.

The mask for a class is the set of candidates satisfying all its equations. For a good list, a class of weight $k$ gives a uniform mask of size $U2^{-k}+O(D+1)$, since the affine solution space has $2^{d-k}$ elements before the exclusions. For two good lists the joint mask has size at most $2^{d-k-g}$ for rank gain $g$. The joint distribution of each pair of masks is invariant under every permutation of the candidate players.

Intersect the masks within each group separately for each list. For a group of total weight $K$ the resulting sizes are $U2^{-K}(1+O(e^{-\Omega(n)}))$ and the overlap is at most
$$
U2^{-K}\left(2^{-\sum_{a\text{ in group}}g_{ia}}+O(e^{-\Omega(n)})\right)
$$
except with doubly exponentially small probability.

To prove this, expose masks one class at a time, keeping the counts for either list and their joint count. At a prefix of weight $s$ divide counts by $R=U2^{-s}$. Given the preceding masks, each updated count $X$ is hypergeometric. For the individual counts the conditional expected normalized update multiplies the preceding normalized value by $1+O(2^{-\eta n/10})$. For the joint count the multiplier is at most $2^{-g}(1+O(1/H))$. If the preceding normalized counts are at most two, the conditional mean $\mu$ of $X$ is at most $3R$. The hypergeometric tail bound gives, for an absolute $c_0>0$ and $h=R2^{-\eta n/40}$,
$$
\Pr(|X-\mu|>h\mid\text{preceding masks})
\le 2\exp\left(-\frac{h^2}{2(\mu+h/3)}\right)
\le 2\exp\left(-c_0 R2^{-\eta n/20}\right).
$$
Since the other group has weight at least $\eta n/8$, we have $R\ge2^{\eta n/8-O(\log n)}$. Starting at normalized value one, the accumulated errors through at most $n$ positive-weight updates remain exponentially small. This proves the estimates by induction, including the bound of two used at each step.

## Last intersection

Write $A,A'$ for the resulting masks from the first group and $B,B'$ for the second. Conditional on the counts and overlaps the two pairs are independent and uniform. Write $a,a',a_0$ and $b,b',b_0$ for the individual and joint sizes in the two pairs. Put $\lambda_i=H2^{-n+t_i}$. For a single list with the stated count estimates the hypergeometric product gives
$$
\Pr(A\cap B=\varnothing)
=\prod_{\ell=0}^{b-1}\left(1-\frac{a}{U-\ell}\right)
=\exp(-ab/U+O(e^{-\Omega(n)}))
=\exp(-\lambda_i+O(e^{-\Omega(n)})).
$$
Indeed $a/U,b/U$ are exponentially small, $ab/U$ is polynomially bounded and $K+L=n-t_i$.

For two lists, expose $A,A'$ and place $B\cap B'$, $B\setminus B'$, $B'\setminus B$ in that order. Their forbidden sets are $A\cup A'$, $A$, $A'$ respectively. In the first two stages no previously placed player uses a forbidden site for the current stage on a successful path. In the last, at most $n^4$ sites of $A'$ were used except with probability $e^{-\Omega(n^3)}$ under the original sampling, since $|B\cap A'|$ is hypergeometric of mean $O(n^2)$. Thus the probability of both empty intersections is at most
$$
\exp\left(-\frac{ab+a'b'-a_0b_0}{U}+\frac{n^4 b'}{U}\right)+e^{-\Omega(n^3)}.
$$
When $\sum_a g_{ia}\ge\eta n/4$, one group has total gain at least $\eta n/8$, so $a_0b_0/U$ is exponentially small. The bound becomes $\exp(-2\lambda_i+O(e^{-\Omega(n)}))$.

## Count of successful lists

Let $Z$ be the fraction of target lists with good exposure and no external winner outside the list. Put
$$
\Lambda=\sum_i\lambda_i\le 2^D mH2^{-n}\le\eta(\ln 2)n^2/100.
$$
The exceptional probabilities in the mask estimates are negligible even relative to $e^{-2\Lambda}$. Multiplying over teams conditional on the exposure and averaging gives
$$
\mathbb EZ=e^{-\Lambda}(1+O(e^{-\Omega(n)})),\qquad
\mathbb EZ^2\le e^{-2\Lambda}(1+O(e^{-\Omega(n)}))+e^{-\eta(\ln 2)n^2/25}.
$$
Thus $\Pr(Z>0)\ge(\mathbb EZ)^2/\mathbb EZ^2\ge1-e^{-\Omega(n)}$, as claimed.

The estimate allows exceptional choices of the bijections. It gives no conclusion when a single parametrization is used against almost all opponents in a team.

OpenAI Codex (GPT-6) developed and drafted this argument under the submitter's direction.
