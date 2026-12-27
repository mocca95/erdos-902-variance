# Restricting the sizes of successive intersections in Schütte tournaments

Tony Montero Canete · 27 December 2026 · [Erdős problem 902](https://erdosproblemaday.com/problem/902)

Let a tournament with at least $n$ vertices have the property that every $n$ vertices have a common predecessor. Thus every list of at most $n$ tests has a vertex beating the whole list. Write $D(P)$ for the set of vertices beating all members of a list $P$. Suppose there are $m$ teams partitioning the vertices. A trace on a team $T$ is $R=T\cap D(P)$ for an arbitrary list $P$, including the empty list.

## Statement

Let $b=b_n\ge1$ be an integer with $b=o(n)$ and let $0\le\eta=\eta_n=o(1)$. Choose $p=p_n\in[1/2,1-\kappa]$ for fixed $0<\kappa\le1/2$ and let $\lambda=\log_2(1/p)$. Assume that whenever a trace $R$ has size at least $b$, every further vertex $y$ satisfies
$$
 |R\cap D(y)|\in\{0,|R|\}\cup[(1/2-\eta)|R|,p|R|].                 \tag{1}
$$
There is no restriction below size $b$. There are two versions. The parameters $a,u$ below are nonnegative integers.

* In the first version (1) includes all games. Each team may have any size at most $2^n n^C$ for fixed $C\ge0$.
* In the second version games inside a team are arbitrary. Traces in (1) use only lists external to their team, and $y$ there must also be external. Assume each team can be blocked by a list of at most $a=o(n)$ external vertices, meaning no member of the team beats that list. Put $a=u=0$ in the first version. One exceptional team may instead have a blocking list of length $u=o(n)$, with $u=0$ when there is no exception. The same size hypothesis applies.

Then
$$
 m\ \ge\ (\lambda-o(1))\, n\ln\frac{n}{b+a+n\eta+\ln n}.          \tag{2}
$$
In particular, $m=O(n)$ is impossible. The first version also holds for a bipartite tournament in which both sides have at least $n$ vertices and satisfy the property for $n$ tests from the opposite side, if the number of opposing teams is polynomial and condition (1) holds on both sides. Lists and new targets for a team come from the opposite side.

The proof extends the elimination by bases argument of [the affine team paper](teams.tex). The main difference is that the tests forcing defeat of an entire trace need no coordinates, and their number stays small even if the last $b$ points have arbitrary behavior.

## A short list forcing defeat of a trace

For every nonempty trace $R$ there is $B\subseteq R$ such that a permitted target $y$ beating all of $B$ leaves $R\cap D(y)=\varnothing$, and
$$
 |B|\le 3b+1+\frac{\ln|R|}{\ln(1/p)}.                        \tag{3}
$$
Call $H_y=R\cap D(y)$ a support. If $|R|<3b$ take $B=R$. If there are no proper nonempty supports, any one point suffices. Otherwise choose a proper nonempty support $A$ and descend to $A$. All nonempty supports disjoint from $A$ are equal. Indeed, writing $H,H'$ for two of them, both have size at least $b$, and
$$
 \frac{|H\cap H'|}{|H|}
 \ge 1-\frac{2\eta}{1/2-\eta}.
$$
This exceeds $p$ for all large $n$. Applying (1) on the trace $H$ and then on $H'$ proves equality. Thus one extra point suffices to hit all such supports. Each descent costs at most one point and reduces the size by a factor at most $p$, proving this bound. A set hitting every nonempty support gives the required implication. This includes $y\in R$, since the aim is that no member of $R$ beats $y$.

## Targets meeting prescribed tests

We can suppose $m\le n\ln n$ since otherwise the result follows. At a stage with active traces $R_i$ keep mass $w_i=|R_i|$, total $W=\sum_i w_i>0$, and choose an active point uniformly over their union. Call this law $\mu$. A new target $y$ keeps exactly those points beating it. In the second version we keep its own team unchanged instead. Let
$$
 B(x,y)=\mathbf1_{x\text{ beats }y}
$$
except that in the second version we put $B(x,y)=0$ for games within a team. For the first version the diagonal indicator is zero. In either version $\operatorname{E}_\mu B(x,y)$ measures the fraction retained apart from the ignored team.

Suppose we want to force the defeat of some selected active traces. Prescribe their test sets from (3). In the second version declare as ineligible all selected teams, the exception if present, and all teams with $w_i> W/h$ where $h\ge1$ is an integer. Include external blocking lists for every ineligible team among the tests. In the first version no team is declared ineligible. Assume the total prescribed tests leave room for $q$ more, where $q\ge\sqrt n$.

There is a target $y$ from an eligible team beating all the selected test sets and satisfying
$$
 \operatorname{E}_\mu B(x,y)\le 1/2+\eta +\frac{4\ln(2m)}{q}.         \tag{4}
$$
The target need not beat the blocking lists. To prove this, draw $q$ further tests independently from $\mu$. For each eligible team $T_j$ of potential targets track those members beating the selected test sets and all extra tests so far. Ignore tests from $T_j$ in the second version. Blocker tests are omitted in the tracking. At least one tracked set survives each realization because the full list has a common predecessor, and blockers force it into an eligible team.

If (4) fails for every candidate in every initial tracked set, consider the conditional average of $B(x,y)$ for $x\sim\mu$ and $y$ uniform on a current nonempty tracked set $V$ of size at least $b$. For each $x$ outside the ignored team, its average over $y$ is $1-|V\cap D(x)|/|V|$ except for a possible diagonal correction, which can only decrease this quantity. By (1) this is at most $1/2+\eta$ unless the whole set is removed. For an ignored test it is zero. Thus the probability of removing the entire tracked set is at least $4\ln(2m)/q$. In the first $\lceil q/2\rceil$ tests the probability a given set stays at size at least $b$ is at most $(2m)^{-2}$. After falling below $b$, the probability any member survives the last $\lfloor q/2\rfloor$ tests is at most $b2^{-\lfloor q/2\rfloor}$, since each fixed candidate is removed by a fresh test with probability greater than $1/2$. A union bound gives the contradiction. In the bipartite case replace $m$ in (4) and this argument by the number of opposing teams.

## The harmonic sum

Let $r=n-t$ at time $0\le t<n$, and put $q=\min(\lceil\sqrt{nr}\rceil+4a,\lfloor(n-u)/2\rfloor)$. In the second version $a\ge1$, since an empty list cannot block a nonempty team and a lone team has no external blocker. When $a>0$, set $h=\lfloor q/(2a)\rfloor$. For $n$ sufficiently large, $q\gg\sqrt{nr}$ and $q\ge 4a$ if $a>0$. Heavy-team blockers cost at most $ah\le q/2$ tests. The exception costs at most $u$. Charge the bound (3) plus $a$ per selected team. The budget $(n-u-2q)_+$ permits (4), including when it is zero.

Since the ignored team contributes at most $1/h$ in the second version, the new total is at most
$$
 W\left(\frac12+\eta+O\left(\frac{a+\ln n}{q}\right)\right).
$$
Here and below constants may depend on $C$, $\kappa$ and the polynomial bound in the bipartite version. Summing $1/q=O(1/\sqrt{nr})$ over times gives $O(1)$. The initial total is at most $m 2^n n^C$. Therefore, with $D=b+a+n\eta+\ln n$ and a constant $K$, every active trace has $\log_2 |R_i|\le r+KD$. By (3) its charge is at most $r/\lambda+K'D$ for a constant $K'$.

Select as many teams as permitted by the uniform upper charge, or all remaining teams if fewer. The latter is impossible, since every selected trace disappears and an active point must remain after $n$ or fewer steps. In the second version the stored traces are supersets of the actual survivors, which is sufficient. Consequently
$$
 m>\sum_{r=1}^n\left\lfloor
 \frac{(n-u-2q)_+}{r/\lambda+K'D}\right\rfloor.
$$
The floors cost $O(n)$, and $\sum_{r=1}^n q/(r+D)=O(n)+O(a\ln(n/D))$. Since $D=o(n)$ and $u=o(n)$ this proves (2).

## An example with two alphabets

A team may have all labels in $\{0,1,2\}^r\times\{0,1\}^s$. For each pair of teams use either a comparison affine in each binary word separately, or the following comparison. Choose a ternary coordinate in one team, a nonconstant affine binary function in the other, and an injection of the two bit values into the three colors. The first team wins exactly when its chosen color differs from the image of the bit. All choices may depend on the pair of teams.

Every external trace in a team is a Cartesian product of coordinate subsets in the ternary word and an affine subspace in the binary word. On a nonempty trace, a proper nonempty restriction retains a fraction $1/2$ or $2/3$. Thus (1) holds with $b=1$, $\eta=0$ and $p=2/3$. If each team plays the binary role in at least one of the comparisons involving a ternary coordinate, that team can be blocked by a single opposing player using the omitted color. For team sizes at most $2^n n^C$, the lower bound is then $(\log_2(3/2)-o(1))n\ln n$ teams even with arbitrary internal games. This example illustrates the hypotheses. It makes no claim that the resulting bound is sharp.
