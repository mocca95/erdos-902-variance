# Four consecutive teams in an additive order

Tony Montero Canete · 27 December 2026 · [Erdős problem 902](https://erdosproblemaday.com/problem/902)

A tournament on at least $n$ vertices has $S_n$ if every $n$ vertices have a common predecessor. A list of targets blocks a team if no member beats the whole list. Repeated targets may be removed and a shorter list may be padded.

## Model and conclusion

Number $m$ teams by $\mathbb Z/m\mathbb Z$. Fix $a$ and write $[z]$ for the representative of $z$ in $1,\ldots,m$. In team $i$ order the other teams by increasing $[i+j+a]$, omitting $i$ itself. Each member has a distinct binary word of length $m-1$ in that order, with all words present. Games within a team are arbitrary.

Let $d,e$ be the positions of $j$ in team $i$ and of $i$ in team $j$. For $i\ne j$ let the member with label $x$ in $i$ beat the member with label $y$ in $j$ if and only if

$$
 x_d+y_e+F_{ij}(x_{<d},y_{<e})=c_{ij}
$$

over the binary field, with $c_{ij}+c_{ji}=1$ and $F_{ji}(y,x)=F_{ij}(x,y)$. The function is unrestricted when $d\ne e$ or $d=e\le 3$. At equal positions $d=e\ge4$, if a monomial of the multilinear polynomial $F_{ij}$ involves both sides, let $U,V$ be the largest indices of its $x$ and $y$ variables. Require

$$
 U+V\le d\qquad\text{or}\qquad \max(U,V)\le d-4.
$$

The conditions on mixed monomials affect only the last three coordinates of each prefix. For $d\ge4$ an arbitrary function of the two prefixes of length $d-4$ is allowed. Separate functions of the individual labels are unrestricted at all positions. There is no uniform degree bound.

**Theorem.** A list of at most $7m/8+O(1)$ targets blocks all teams. Consequently $S_n$ implies $m\ge (8/7)n-O(1)$.

This excludes the order $O(n2^n)$ for the stated rules. The conclusion depends on the specified terms of the polynomial and on exact additive orders. It leaves unrestricted tournaments open.

Absorb constants into $c_{ij}$. At a pair with equal positions $d$, write the pure terms as $A_{i,d}(x_{<d})+A_{j,d}(y_{<d})$, with zero constant terms. In each team replace every coordinate $x_d$ by $x_d+A_{i,d}(x_{<d})$, taking $A_{i,d}=0$ at unused positions. This is well-defined since there is just one opponent team at each position. The triangular bijection has an inverse of the same form. In the new coordinates the pure terms at equal positions vanish. Inverse substitution in mixed terms cannot increase the maximum indices on either side or turn a mixed term into a pure term. Unequal-position comparisons remain triangular.

## A local saving

Fix a team $j$ and a base target $y$ in it. For each integer position $b$ with $3\le b\le m-3$ put

$$
 k=j-b,\qquad \ell=k-1,\qquad i_r=r-k-a\quad(0\le r\le3).
$$

Thus $[i_r+j+a]=b+r$. Use a position with the following properties.

* The four teams $i_r$ differ from $j$. Their positions in team $j$ are $q,q+1,q+2,q+3$ with $q\ge3$, and team $j$ has position $q+r$ in team $i_r$.
* For $r=1,2,3$ the positions in the pair $i_r,k$ are both $r$. For $r=2,3$ the positions in $i_r,\ell$ are both $r-1$. These pairs are between distinct teams.

Write $c_r=c_{i_r k}$ for $1\le r\le3$ and $d_s=c_{i_{s+1}\ell}$ for $s=1,2$. Let $\theta$ be the coefficient of $x_1 w_1$ in $F_{i_3 k}(x,w)$.

**Claim.** If $\theta\ne d_1$, at most three additional targets block the four teams $i_0,i_1,i_2,i_3$.

Suppose that no three additional targets can block the four teams. Fix $r\in\{1,2,3\}$. Take $r$ additional targets in $j$, differing first from $y$ at the respective positions $q,q+1,\ldots,q+r-1$. They block $i_0,\ldots,i_{r-1}$. In $i_r$ add the equation for the base to each equation for an additional target. The equation for first difference at $q+t$ uses only candidate bits $x_1,\ldots,x_{r-t}$. Indeed a surviving mixed monomial has $V\ge q+t\ge q+r-3$, hence $U\le r-t$.

Keep all target prefixes through $q+r-1$ arbitrarily fixed subject to the given first differences. The $r$ target bits at $q+r$ are still independent choices, giving all right sides for the $r$ difference equations without changing the functions on the left. The map from the first $r$ candidate bits to those left sides must be onto. Otherwise one assignment blocks $i_r$ as well, and each team after $i_r$ needs only one further target in $j$ differing first from the base at that team's position. The total additional cost would be three. The map is thus bijective. Since only the first difference equation can involve $x_r$, its left side must toggle when $x_r$ is flipped, for every fixed earlier prefix.

Now fix any one target $y'$ differing first from $y$ at $q$. This already blocks $i_0$. Applying the preceding argument with this first prefix for each $r$, the necessary equations to beat both targets in $i_1,i_2,i_3$ respectively are

$$
 x_1=v_1,\qquad
 x_2+\alpha x_1=v_2,\qquad
 x_3+\beta x_2+\gamma x_1+\delta x_1x_2=v_3.                 \tag{1}
$$

Here $v_r=y_{q+r}+y'_{q+r}$. The left sides have no constant terms by the normalization.

## Varying the target prefix

The coefficient $\alpha$ depends on $v_1$, and $\beta,\gamma,\delta$ depend on $v_1,v_2$. We first show that for some constants
$$
 \alpha=\alpha_0+v_1,\qquad
 \beta=\beta_0+v_1,\qquad
 \gamma=\gamma_0+v_2+\rho v_1,\qquad
 \delta=\delta_0.                                            \tag{2}
$$

To see this, take two additional targets $y',y''$ in $j$, each differing first from $y$ at $q$, and differing from one another first at $q+t$, where $1\le t<r\le3$. For every $u\in\{1,\ldots,r-1\}$ other than $t$, include one more target differing first from $y$ at $q+u$. The $r$ additional targets block $i_0,\ldots,i_{r-1}$. In $i_r$ use the same difference equations as before, except that the equation for $y''$ uses its difference with $y'$ instead of $y$. This is an invertible change of the difference equations, so the right sides still take all values. With the target prefixes through $q+r-1$ arbitrarily prescribed as above, the map must again be bijective.

The equation for the difference between $y'$ and $y''$ uses at most the first $r-t$ bits of $x$. In the order of increasing prefix length we have one equation for each length $1,\ldots,r$. A triangular bijection must toggle its output of index $p$ when input bit $p$ changes. Indeed the first $p$ outputs depend only on the first $p$ inputs, so the map on every prefix is onto and hence bijective. Therefore the difference between the two left sides for $y',y''$ has the form $x_{r-t}$ plus a function of earlier bits.

For $r=2,t=1$ this gives the formula for $\alpha$. For $r=3,t=1$ it says that $\beta$ toggles and $\delta$ stays fixed when $v_1$ changes, for any two values of the second bit. For $r=3,t=2$ only $\gamma$ changes, by one. This proves (2).

## Two auxiliary teams

A target $w$ in $k$ gives the respective equations in $i_1,i_2,i_3$
$$
 x_1=w_1+c_1,\qquad
 x_2+\lambda w_1x_1=w_2+c_2,\qquad
 x_3+A x_2+B x_1+D x_1x_2=w_3+c_3.                          \tag{3}
$$

Here $\lambda$ is a bit and $A,B,D$ are arbitrary functions of $(w_1,w_2)$ vanishing at $(0,0)$ by normalization. A target $h$ in $\ell$ imposes in $i_2$ and $i_3$, respectively,
$$
 x_1=h_1+d_1,\qquad x_2+\mu h_1 x_1=h_2+d_2                 \tag{4}
$$
for a bit $\mu$. If $w$ alone blocks two of $i_1,i_2,i_3$ together with the base and $y'$, we can block the remaining team with one more target from $j$. Otherwise it suffices to block all three using $w,h$ together with that same pair.

Write $s=v_1+c_1$ and $p=v_2+c_2$. Taking $w_1=s+1$ blocks $i_1$. If $\alpha=\lambda w_1$, take $w_2=p+1$ to block $i_2$ as well. Hence $\alpha=\lambda(s+1)+1$ for both values of $v_1$. By (2) this requires $\lambda=1$ and $\alpha=s$.

Keep $w_1=s+1$ and take $h_1=p+w_2+d_1+1$. In $i_2$, equations (1) and (3) require $x_1=p+w_2$, contrary to (4). In $i_3$, substitute $x_2=\mu h_1x_1+h_2+d_2$ into the sum of (1) and (3). The coefficient of $x_1$ becomes
$$
 (\beta+A)\mu h_1+\gamma+B+(\delta+D)(\mu h_1+h_2+d_2).
$$

If it is zero, choose $w_3$ to contradict the constant equation, blocking all three. Hence it must be one for all choices of $v_1,v_2,w_2,h_2$. Varying $h_2$ forces $D=\delta$. Since $\delta$ is constant, $(w_1,w_2)$ takes all values and $D(0,0)=0$, both vanish. We are left with
$$
 (\beta+A)\mu(p+w_2+d_1+1)+\gamma+B=1.
$$

Flipping $v_2$ changes $p$ and $\gamma$ and preserves $\beta,A,B$. Thus $\mu=1$ and $\beta+A=1$. From (2) and $A(0,0)=0$ we obtain $A=w_1$ and $\beta=s$. Moreover $B=\gamma+p+w_2+d_1$. By (2) and $B(0,0)=0$ this has the form $w_2+\rho w_1$. The coefficient of $x_1w_1$ in the comparison is $\theta$, so $\rho=\theta$ and
$$
 \gamma=p+d_1+\theta(s+1).
$$

Now change to $w_1=s$, $w_2=p+1$. Equations (1) and (3) in $i_2$ contradict one another. In $i_3$ their left sides agree because $\beta=s$ and, by $\theta\ne d_1$, we have $\gamma=p+1+\theta s$. Choosing $w_3$ blocks $i_3$. A last target in $j$ differing first from the base at $q+1$ blocks $i_1$. This proves the claim.

## Counting positions with the local saving

Call $k$ regular when $T=[-2k-a]$ lies in $[10,m-10]$. Only $O(1)$ values of $k$ fail this condition, since a residue under multiplication by two has at most two inverse images. On regular indices the diagonal positions before omission of the teams $k,\ell,i_0,i_1,i_2,i_3$ are

$$
 m-T,\quad m-T-2,\quad T,\quad T+2,\quad T+4,\quad T+6.
$$

These formulas establish the required small positions for the pairs with $k$ and $\ell$. They also show that those comparisons are external, since otherwise a diagonal position would be at most three.

The involution $k\mapsto k'=3-k-a$ interchanges $k$ and $i_3$. Discard the $O(1)$ indices for which either member is not regular. There are no remaining fixed points. In the reverse direction $\ell'=i_2$ and $i'_2=\ell$. The coefficient $\theta$ is unchanged by transposition, whereas $d_1$ is replaced by $1+d_1$. Thus $m/2-O(1)$ indices $k$ have $\theta\ne d_1$.

For each of these $k$, set $j=k+b$ and consider the integers $5\le b\le m-3$ in either of the two intervals

$$
 b<T/2\qquad\text{or}\qquad b>(m+T)/2 .
$$

Together they give $m/2-O(1)$ choices uniformly. In the first interval the diagonal position for $j$ is $m+2b-T>b+3$, and the diagonal position $T+2r$ for $i_r$ exceeds $b+r$. Thus $q=b$ and these four comparisons all have equal positions. In the second interval the diagonal position for $j$ is $2b-T-m<b$, and $T+2r<b+r$ for every $0\le r\le3$. Here $q=b-1$. All four comparisons are external in both intervals.

For each such $k$, the block $i_0,\ldots,i_3$ is independent of the chosen $j$. The admissible indices $j=k+b$ include a circular interval of length at least $m/4-O(1)$ since we have two intervals. Fix five teams spaced around the circle with gaps at most $\lceil m/5\rceil$, and one base target in each. For large $m$ at least one of these teams is admissible for each $k$ under consideration.

The starts $i_0$ are all distinct. Omit starts with $[i_0]>m-3$ and take the largest class of the remaining $[i_0]$ modulo four. This gives $B\ge m/8-O(1)$ disjoint blocks. Use the claim on each with an admissible base. Each remaining team is blocked by one additional target in a base team different from it, differing first from that base at the position of the uncovered team. The total is at most

$$
 5+3B+(m-4B)=m+5-B,
$$

as required.

## Restricting only the first few positions

**Corollary.** For an integer $1\le L\le m/5$, impose the mixed monomial condition only at equal positions $4\le d\le L+5$. Keep all other comparisons triangular in the same orders. A list of at most

$$
 7m/8+\lceil m/L\rceil+O(L)
$$

targets blocks every team. In particular just eleven positions, $4$ through $14$, suffice to exclude order $O(n2^n)$ for this model.

The local argument uses the index condition only at positions $q+1,q+2,q+3$. The normalization preserves it there even if all other positions are unrestricted. From the $m/2-O(1)$ indices with the local saving discard those with $T\le 2L+4$. This costs $O(L)$ since each residue has at most two inverse images. For every remaining index use the $L$ consecutive choices $3\le b\le L+2$. These lie in the first interval $b<T/2$, so $q=b$ and all three required positions are in the stated range.

Take $\lceil m/L\rceil$ base teams with circular gaps at most $L$. Every retained block has an admissible base. As above choose at least $m/8-O(L)$ disjoint blocks, proving the bound. Taking $L=9$ gives at most $71m/72+O(1)$ targets, so $S_n$ implies $m\ge (72/71)n-O(1)$.

**Seven positions.** It also suffices to impose the mixed monomial condition at equal positions in $\{4,5,6,8,9,10,11\}$ alone. Then $S_n$ implies $m\ge(216/215)n-O(1)$.

Retain the $m/2-O(1)$ indices $k$ with the saving and with $T>16$. Use only $b=3,7,8$, so $q=b$ and the three required positions are always in the stated set. In the linear order of representatives $[k]$, greedily choose a pair at distance $4$ or $5$. The two corresponding blocks of four consecutive teams are disjoint. They have a common admissible base, namely $j=k+7$ or $j=k+8$ respectively, where $k$ is the smaller representative. Delete all available indices within circular distance three of either member and repeat. At most twelve indices are deleted at each step. The deletions ensure that all chosen blocks are disjoint.

At termination at most four indices remain in any nine consecutive integers. Indeed, the differences $4$ and $5$ in such an interval include the edges of a cycle of length nine, obtained by adding four modulo nine. Partitioning into intervals of length nine leaves at most $4m/9+O(1)$ indices in total. Thus the number $P$ of chosen pairs satisfies

$$
 12P\ge m/2-4m/9-O(1),\qquad P\ge m/216-O(1).
$$

Each pair uses one base target and at most six more targets to block eight teams. Two further base targets in distinct teams suffice to let every remaining team be blocked by one additional target. The total is at most $7P+2+(m-8P)=m-P+2$, as claimed.

## Allowing some changes of order

For a sequence of tournaments in this model, suppose every order remains a permutation of the other teams, with $o(m^2)$ individual position entries changed from the prescribed additive orders after diagonal omission. Assume all but $o(m)$ teams keep their first three entries unchanged. Allow $o(m^2)$ exceptional pairs in the mixed monomial condition, keeping all comparisons triangular in their actual orders. Then $7m/8+o(m)$ targets still suffice.

Indeed discard the indices $k$ for which one of $k,\ell,i_0,i_1,i_2,i_3$ or their counterparts under the involution has any of the first three entries changed. Each of these team labels is a bijection of $k$, so this discards $o(m)$ indices. The low comparisons and the involution argument still apply to the rest. Use the normalization in the actual orders.

For each of the $m/2-o(m)$ remaining favorable indices there were at least $m/2-O(1)$ possible starts $b$ with $5\le b\le m-3$. Discard $(k,b)$ if for some $r$ the pair $i_r,j$ has changed position in either direction or is a polynomial exception. Each ordered pair identifies at most one $(k,b)$ for each fixed $r$ and direction, so the total loss is $o(m^2)$. All but $o(m)$ favorable indices retain at least $m/3$ choices of base team. A list of $\lceil 3\ln m\rceil$ independent uniform base teams misses any one of these sets with probability at most $(2/3)^{\lceil 3\ln m\rceil}$. The union bound is $o(1)$, so take a list hitting all of them and add a second distinct team if necessary. The disjoint block argument again gives at least $m/8-o(m)$ savings, at a base cost of $O(\ln m)$.

The [earlier rigidity theorem](triangular.md) controls the average absolute rank error. It does not imply the entrywise agreement or polynomial assumptions used here.

## Reproduction

The [finite checks](antidiagonal.py) with [recorded output](antidiagonal.txt) are separate from the proof. The first search checks all $65{,}536$ parameter assignments after (2) with $\theta\ne d_1$, using $s,p$ in place of $v_1,v_2$ and translating the freely chosen bits $w_3,h_2$. A second enumeration specializes to the reduced comparison, letting the coefficients in (1) vary freely. The program also checks the position formulas with $b\ge5$ through order 64 and all subsets of a nine-point interval used for the seven-position corollary.

OpenAI Codex (GPT-6) developed and drafted this argument under the submitter's direction.
