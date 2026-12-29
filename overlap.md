# An order threshold for independent tables in Schütte tournaments

Tony Montero Canete · 29 December 2026 · [Erdős problem 902](https://erdosproblemaday.com/problem/902)

A tournament has $S_n$ if every $n$ players have a common predecessor. In the [active team construction](active.md) there is a threshold in the leading coefficient, for every fixed admissible dimension ratio $a$. Below $(1-a^2)\ln 2$ the probability of $S_n$ tends to zero, above it the construction works with probability tending to one. The converse allows the projections for a game to depend on **both** tags. It bounds a probability in a random model and leaves the minimum order over all tournaments open.

We prove three versions. The first uses only independent fair game matrices between tags. The second permits arbitrary functions of the two vector labels and requires complement invariance and a fixed chance of a constant result. The third uses linear forms and a bias bound. All use the same second moment of a weighted count of uncovered lists.

## Model and statements

There are $m\ge n^4$ teams with $B\ge1$ tags each and $H=2^d$ main players per tag. Write
$$
      N=mBH\sim C n^2 2^n,\qquad d/n\longrightarrow a\in[0,1),
      \qquad C>0 .
$$
For each unordered pair of tags on different teams draw the entire matrix of games independently, with each game marginally fair. Internal team games can be chosen arbitrarily, even after seeing the other games.

A test is an ordered uniform choice of $n$ distinct teams and an independent uniform tag and player within each of them. Allow auxiliary players. The entire array of auxiliary results against main players must be independent of the family of main matrices between teams. Require that the probability **any** of them beats a random test tends to zero, averaged over test and games. The parameters of the model, including the projections below, are fixed before the game draws.

Under each of the following conditions, the probability of $S_n$ tends to zero.

1. With only the preceding assumptions, $C<(1-a)^2\ln 2$.
2. Suppose a matrix is constant with probability at least a fixed $\rho>0$ and its distribution is invariant under complementing all entries. Then $C<(1-a)\ln 2$ suffices. Here and below a probability lower bound on matrices is required for every pair.
3. Suppose $0<a<1-\rho$, with fixed $0<\rho<1$. Use $V=\mathbb F_2^d$ for the labels. For each unordered pair of tags $c,u$ on distinct teams, sample a fair bit and independently declare the table active with probability $q=1-\rho$. When inactive, every game in the matrix uses the bit. When active, add
$$
                      v_{c,u}^T x+v_{u,c}^T y
$$
to the bit, with $x$ in $c$ and $y$ in $u$. Use a fixed ordering to interpret which side a one favors. Assume uniformly for every $c$ and $z\ne0$, for $u$ uniform over tags on other teams,
$$
              \left|\mathbb E_u(-1)^{v_{c,u}^T z}\right|=o(1).          \tag{1}
$$
Then $C<(1-a^2)\ln 2$ suffices.

In all three statements one can replace $N\sim Cn^2 2^n$ by $N\le Cn^2 2^n$ if $\log_2(mB)=(1-a+o(1))n$. If $N2^{-n}=o(1)$ a single test suffices by the union bound, including occupied-team candidates as below. In particular the statements also rule out any sequence $N=o(n^2 2^n)$ under the respective hypotheses, by passing to subsequences on which $N2^{-n}$ tends to zero or stays bounded away from zero.

## Weighted failures

Call a main tag eligible for $T$ if its team is absent from test $T$. Write $p_c(T)$ for the probability that at least one player of such a tag $c$ beats $T$. It is at most $h_0=H2^{-n}=2^{-\Omega(n)}$. The event $F_T$ of no eligible success has probability
$$
              P_T=\prod_{c\ {\rm eligible}}(1-p_c(T))
                  \ge\exp(-(C+o(1))n^2).
$$
We will sometimes condition the test distribution on a set of tag lists of probability $1-o(1)$, independently of all games. Write
$$
                  Z=\mathbb E_T\frac{\mathbf 1_{F_T}}{P_T}.
$$
This has mean one and avoids needing estimates of $P_T$ to small **relative** error.

An occupied-team player must beat the other $n-1$ teams in the test. The probability that any such player does so is at most $n(N/m)2^{1-n}=o(1)$. This relaxed event is independent of $F_T$ because only matrices between occupied teams occur. The auxiliary success event is also independent of $F_T$ for fixed tests. Its average probability remains $o(1)$ under the optional conditioning. Consequently the part of $Z$ contributed by tests with either kind of success has expectation $o(1)$. Once $\mathbb E Z^2\le 1+o(1)$, Chebyshev and Markov give an uncovered test with high probability.

For two independent tests $T,T'$ let $D$ consist of tags outside both sets of occupied teams. Write $p_{12,c}$ for the probability that $c\in D$ supplies a winner for each test, allowing two different winners. Dropping restrictions outside $D$ in the joint event costs a factor at most $(1-h_0)^{-2nB}=1+o(1)$ in the ratio, since $nBh_0=O(n^3/m)$. Multiplying over $D$ gives
$$
 \frac{\Pr(F_T\cap F_{T'})}{P_T P_{T'}}
 \le (1+o(1))\exp\left((1-h_0)^{-2}\sum_{c\in D}p_{12,c}\right).        \tag{2}
$$
Indeed, the ratio for one tag is one plus
$(p_{12,c}-p_c(T)p_c(T'))/((1-p_c(T))(1-p_c(T')))$. In particular (2) is at most $\exp((C+o(1))n^2)$. All these errors are uniform.

Suppose $t=n-k$ **tags** coincide, whether or not the labels coincide. For any integer $0\le t_0\le n$, a union bound over positions and matches gives
$$
 \Pr(t\ge t_0)\le (1+o(1))\binom{n}{t_0} n^{t_0} ((m-n)B)^{-t_0}
           \le 2^{-(1-a)t_0 n+o(n^2)}.                               \tag{3}
$$
The first factor allows the optional conditioning. Without it, one may reveal the second test successively given the first.

Under only the basic hypotheses $p_{12,c}\le H^2 2^{-n-k}$, by summing over two players and ignoring the second requirements on shared tags. For $k\ge(a+\delta)n$ with fixed $\delta>0$ this gives $o(n^{-2})h_0$, so (2) is at most $1+o(1)$. Else (3) and the uniform bound on (2) make the contribution to $\mathbb E Z^2$ negligible if $C<(1-a)(1-a-\delta)\ln 2$. This proves statement 1.

## Counting signatures

For statement 2, sample each matrix up to complement and then choose its sign by an independent fair bit. Fix the unsigned matrices for tag $c$ against all $n+k$ target tags. Each possible winner specifies its required signs on the shared tags, a string $s$. For the two tests respectively, let $b_s,b'_s$ count players in $c$ prescribing $s$ there. Let $J,J'$ count nonconstant matrices on their respective private sets of $k$ tags. Given the shared signs $s$, the number of sign strings on the private tags compatible with some winner is at most $\min(b_s,2^J)$ for the first test, and similarly for the second. Thus the number of joint sign strings giving both successes is at most
$$
    \sum_s\min(b_s,2^J)\min(b'_s,2^{J'})
           \le 2^{(J+J')/2}\sum_s\sqrt{b_s b'_s}
           \le H2^{(J+J')/2}.
$$
Divide by $2^{n+k}$ and average to obtain
$$
              p_{12,c}\le h_0(1-\rho+\rho/\sqrt2)^{2k}.                \tag{4}
$$
Hence $k\ge\delta n$ suffices for (2) to be at most $1+o(1)$. In the remaining range use (3) with $C<(1-a)(1-\delta)\ln 2$. This proves statement 2.

There is also a dimension obstruction under these hypotheses. If $a>1-\rho$, condition on a fixed test. For a fixed player required to beat the other teams, the unsigned matrices retain their original distribution given success. The number of nonconstant matrices is greater than $(1-\rho+\xi)n$ with exponentially small conditional probability for fixed $\xi>0$. Summing these atypical success probabilities over the main players costs $o(1)$. In the typical case a whole eligible tag has at most $2^{(1-\rho+\xi)n}$ possible sign strings, so summing over $mB$ tags costs $o(1)$ for $\xi<a-1+\rho$. Occupied teams are covered by the earlier estimate. This last argument works even for $d/n\to1$. Together with statement 2 it excludes a subquadratic factor in place of $n^2$ for any dimension sequence with fixed $\rho>0$ in this model.

## The linear case

For fixed $c\in D$, condition on which of its tables are active. Form the matrix of the rows $v_{c,u}^T$ on those active tests in $T$, and similarly for $T'$. Let their ranks be $r,r'$ and the rank on the active shared tags be $r_s$. Write $y_u,y'_u$ for the two labels on each shared tag. Define
$$
   b_c=(v_{u,c}^T(y_u+y'_u))_{u\ {\rm shared}},\qquad
   L_c=\{(v_{c,u}^T z)_{u\ {\rm shared}}:z\in V\}.
$$
Compatibility means that $b_c$ agrees with some word in $L_c$ on the active shared tags. The two affine spaces of required signs on the shared tags have the same direction. They coincide exactly in the compatible case. Each of the $2^{r_s}$ common strings then has $2^{r-r_s}$ private extensions for the first test and $2^{r'-r_s}$ for the second. Hence
$$
   p_{12,c}=2^{-n-k}\mathbb E\left[\mathbf1_{\rm compatible}
                          2^{r+r'-r_s}\right]
              \le h_0\Pr(\text{compatible}) .                          \tag{5}
$$
This uses $r\le d$ and $r'-r_s\le k$.

Fix $a<q_0<q$. We can sample active positions in $T$ in two stages, first including each with probability $q_0$ and then each remaining position independently with probability $p_*=(q-q_0)/(1-q_0)$. We first ensure that the initial rows typically span $V$.

For fixed $c$ and a random test avoiding its team, the probability of failing to span after the first stage is at most $e^{-\gamma n}$ for some fixed $\gamma>0$. Indeed the number selected is at least $(a+q_0)n/2$ apart from exponentially small probability. Sample the tags independently from other teams before requiring distinct teams, a conditioning of probability $1-o(1)$. For any nonzero $z$ the chance that all selected rows annihilate $z$ before the conditioning, given which positions are selected, is at most $(1/2+o(1))^{(a+q_0)n/2}$ by (1). The union bound over $z$ proves the assertion. Thus by averaging and Markov we may condition the test on tag lists for which, except for at most $e^{-\gamma n/3}mB$ eligible tags $c$, the first-stage failure probability is at most $e^{-\gamma n/3}$. This conditioning has probability $1-o(1)$ and leaves all labels independent and uniform.

Take small fixed $0<\epsilon<1/2$ and then $\delta>0$ small enough that
$$
       \delta<1-a,\qquad 2^\delta(1-p_*)^\epsilon<1 .
$$
By (4) it remains to consider $k<\delta n$. Call $c\in D$ close if the Hamming distance of $b_c$ from $L_c$ is at most $\epsilon n$. Apart from the first-stage exceptions for $T$, for each tag that is not close,
$$
      \Pr(\text{compatible})\le e^{-\gamma n/3}
                                       +2^k(1-p_*)^{\epsilon n}.        \tag{6}
$$
In fact, on first-stage spanning, deleting the private positions leaves rank at least $d-k$. At most $2^k$ shifts $z$ are consistent on the first-stage shared positions. Each has more than $\epsilon n$ disagreements on shared positions left for the second stage. This proves (6).

If fewer than $\zeta mB$ tags are close, (5) and (6) bound (2) by $\exp((\zeta C+o(1))n^2)$. Choose the fixed $\zeta>0$ small enough that $\zeta C<(1-a)(1-\delta)\ln2$. Then (3) makes this contribution negligible. We need an additional cost for having many close tags simultaneously.

### Label cost

Fix the two lists of tags. On the shared positions the differences $y_u+y'_u$ are independent uniform vectors. Let $\ell=d-\lceil\sqrt n\rceil$. Sample $\ell$ additional tags $c_1,\ldots,c_\ell$ independently and uniformly with replacement from all $mB$ tags, independently of labels. We claim
$$
  \Pr(\#\text{ close}\ge\zeta mB\mid\text{tag lists})
      \le 2^{-\ell(t-d)+\ell n h_2(\epsilon)+o(n^2)},                  \tag{7}
$$
where $h_2$ is binary entropy in bits.

To see this, fix labels with at least $\zeta mB$ close tags. Conditional on every sample being close, for each shared $u$ and at each draw the probability of $v_{u,c_i}$ lying in the span of the preceding vectors at $u$ is at most
$$
                           (2^{\ell-d}+o(1))/\zeta=o(1).
$$
Indeed, the indicator of a subspace of dimension at most $\ell$ is the average of the binary characters in its annihilator. Use (1) with first argument $u$, then restrict to the close set, which excludes its own team. Thus the expected sum over $u$ of the deficiencies
$\ell-\operatorname{rank}(v_{u,c_i}^T)_{1\le i\le\ell}$ is $o(n^2)$ uniformly. By Markov there is a deterministic $o(n^2)$ bound on this sum that holds with probability at least $1/2$ under the conditioning. So with probability at least $\zeta^\ell/2$ the sampled tags are all close and have total rank at least $\ell t-o(n^2)$.

Conversely, fix any sampled tuple in $D$ with this rank property before exposing the labels. The $\ell$ by $t$ array with rows $b_{c_i}$ is uniform on a subspace of dimension at least $\ell t-o(n^2)$ by independence of the input columns. A close row has at most $2^{d+n h_2(\epsilon)}$ possibilities by the binary Hamming ball bound, padding errors to length $n$. Count arrays and divide the resulting probability bound by $\zeta^\ell/2$. This gives (7), with no factor exponential in $n^2$ for choosing the sampled tags.

Combining (3) and (7), the probability of the last case is at most
$$
             2^{-(1-a^2-\delta-a h_2(\epsilon)+o(1))n^2}.
$$
For $C<(1-a^2)\ln 2$ first choose $\epsilon$ and then $\delta$ small enough that this beats the uniform exponential bound in (2). This completes the second moment proof of statement 3.

## Application

In [the active team construction](active.md) we have $v_{c,u}=v_{\mathrm{team}(u)}$, (1) holds by the team bias condition and $\rho=1/4$. For each fixed $0<a<\ln(7/4)$ the auxiliary condition holds for the stated parameter choices. Indeed, the expected numbers of successful guards, hyperplane reserves and reserves with marks on a random test are respectively at most
$$
 (2p)^n,\qquad (1+o(1))[\alpha(1+\beta+o(1))]^n,\qquad
                   [2t_0(1-3\varepsilon/4)]^n.
$$
For the middle bound first average over independent teams and then impose distinctness. For the last, marks are independent on distinct teams and $2t_0=1+b'\varepsilon$ with $b'<3/4$. Each bound tends to zero. Thus statement 3 and the upper bound there give the claimed threshold for fixed $a$, with no assertion at equality. For the endpoint converse at $a=\ln(7/4)$ keep the same auxiliary laws with $b'<\ln(7/4)$ and the same bias bound. This requires no choice of $b,b'$ above $a$. The preceding estimates and statement 3 still apply. For $a>\ln(7/4)$ the dimension obstruction in that note uses its own hypotheses, including its condition (11) and at least $n$ tags per team. Its condition on zero labels alone need not imply our auxiliary hypothesis on random labels. Together the results explain the limiting coefficient $(1-\ln^2(7/4))\ln 2$ for the original construction.

## Checks

Run `make overlap` with Python 3.10+ for [the program](overlap.py) and [output](overlap.txt). The finite examples test the joint probability calculation separately from the asymptotic proof.

OpenAI Codex (GPT-6) developed and drafted this argument under the submitter's direction.
