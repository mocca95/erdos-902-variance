# Groups of targets and the ranks of blocks in Schütte tournaments

Tony Montero Canete · 29 December 2026 · [Erdős problem 902](https://erdosproblemaday.com/problem/902)

A tournament of order $M\ge n$ has $S_n$ if every $n$ players have a common predecessor, one player beating them all. Partition the players into $m$ teams. We ask how simple the matrix of results can be between two teams. Games inside teams are unrestricted. For example, suppose the tournament has $S_n$, $M=O(n2^n)$ and $m$ is polynomial in $n$. On an induced subtournament of order $\Omega(M)$, the average real rank over all ordered team pairs (including a team paired with itself), weighted by their sizes in the subtournament, is $\Omega(n/(1+\ln m)^2)$. The same lower bound holds for ranks of approximations with any fixed mean square error less than one for signs, as specified below. There are also bounds for randomized labels.

We sample small groups of independent targets from the same team. Pairs and singletons suffice for the rank estimate. For larger groups we characterize exactly the profiles of group sizes satisfying a logarithmic inequality for every matrix and its complementary transpose. The [profile used for active teams](active.md) is extremal. We apply it to arbitrary tournaments and bound the cost of letting the label of the predecessor depend on the sampled groups. These restrictions leave the order of growth in problem 902 open.

## A bound for every labelling rule

Fix $t\ge1$ and assume that every list of $t$ targets has at least $m_0\ge1$ common predecessors. Repeated entries are allowed. Use natural logarithms and write
$$
 B=\ln\frac{M}{m_0 2^t}.
$$
Greedy halving of the candidate set, by a player of maximum outdegree within it, shows $B\ge0$. For $S_n$ with $n\ge2$ take $t=n-1$ and $m_0=n+1$. Indeed if at most $n$ players beat an $(n-1)$-set, one additional player beating them all can be found by padding and applying $S_n$. This contradicts $S_n$ for the extended list.

Give each player a label by any fixed channel with finite output set, which may just be the player's team. For a law $p$ on players let $w$ be the law of the label and $q_i$ the law of the player given label $i$. Omit labels of mass zero. Write $I$ for the mutual information between the player and the label, and $D(p)$ for relative entropy to the uniform law on all $M$ players.

The sign $S(y,x)$ is one for a win by $y$, minus one for a loss and zero on the diagonal. Set
$$
 C_{il}=\mathbb E_{X,X'\sim q_l}
 \left(\mathbb E_{Y\sim q_i}S(Y,X)S(Y,X')\right)^2,
 \qquad C=\sum_{i,l}w_i w_l C_{il}.
$$
Draws in these definitions are independent.

**Theorem 1.** For any fixed labelling rule and $0<\alpha\le1$, there exists a law $p$ such that, for $k=\lfloor\alpha t/10\rfloor$,
$$
             D(p)+\frac{\alpha k}{9} C\ \le\ B+\alpha I .               \tag{1}
$$
In particular the coefficient of $C$ is at least $\alpha^2 t/180$ when $\alpha t\ge10$.

Here $C_{il}$ is the sum of fourth powers of the singular values of the matrix
$$
                  (\sqrt{q_i(y)}\,S(y,x)\sqrt{q_l(x)})_{y,x}.
$$
The sum of squares is $s_{il}=\mathbb E S(Y,X)^2$, so the rank is at least $s_{il}^2/C_{il}$ when $s_{il}>0$. More generally suppose matrices $R_{il}$ have ranks $r_{il}$ and average weighted squared error
$$
 e=\sum_{i,l}w_iw_l\mathbb E_{Y\sim q_i,X\sim q_l}
                        (S(Y,X)-R_{il}(Y,X))^2.
$$
Projection onto the column space of the similarly weighted approximation retains squared norm at most $\sqrt{r_{il}C_{il}}$ by Cauchy–Schwarz on the singular values squared. The residual is no larger than the error. Hence
$$
        1-\sum_y p_y^2-e\le\sqrt{C\sum_{i,l}w_iw_l r_{il}}.             \tag{2}
$$
With $M=2^{n+o(n)}$, $S_n$, $m=\exp(o(n))$ labels and $\alpha=1$, the law has entropy at least $\ln M-B-\ln m=(1-o(1))\ln M$, so $\max p_y=o(1)$ by separating the heaviest atom. Thus the mean rank for error at most $1-\delta$, with any fixed $\delta>0$, is $\Omega_\delta(n/(1+B+\ln m))$.

**Ordinary matrices on a large subset.** Suppose $S_n$ and $M\le A n2^n$ for a fixed $A\ge1$. For a deterministic partition into $m$ teams take $\alpha=1/(1+\ln m)$. Then $D(p)\le\ln(2A)+1$ and $C=O_A((1+\ln m)^2/n)$ by (1), also when $\alpha t<10$ since $C\le1$. There is a set $G$ of $p$-mass at least $1/2$ on which
$$
                  1/4\le Mp_y\le L_A
$$
for a constant $L_A$. Indeed the positive part of $\ln(Mp_y)$ has expectation at most $D(p)+\exp(-1)$, by the minimum of $z\ln z$. Choose $\ln L_A=4(\ln(2A)+2)$ and apply Markov's inequality. The lower cutoff loses mass at most $1/4$.

Consequently $|G|\ge M/(2L_A)$. Retain the teams for which the fraction of $p$-mass in $G$ is at least $1/4$, and replace $G$ by its intersection with their union. This leaves $|G|\ge M/(4L_A)$. For the uniform law on this final set, the weight of each team is at most $16L_A w_i$, and its conditional probabilities on the team are at most $16L_A q_i(y)$. For the latter bound use $w_i\le4 L_A|G\cap T_i|/M$ where $T_i$ is team $i$, and $p_y\ge1/(4M)$ in $G$. Multiplying a matrix on either side by a diagonal matrix of norm at most $b$ increases each singular value by at most a factor $b$. Thus the fourth moment for the uniform law on $G$ is still $O_A((1+\ln m)^2/n)$. Applying (2) to this law proves the assertion in the introduction, allowing error at most $1-\delta$ averaged over ordered pairs in $G$. This uses the sizes of the teams in $G$ as weights.

## Sampling the groups

We give a common argument for different group counts $n_j$ with $\sum_{j\ge1}j n_j=t$. Independently for each of the $n_j$ groups of size $j$, draw a label $l$ with law $w$ and then $j$ independent targets $X_1,\ldots,X_j$ with law $q_l$. A group $G_b$ records the label and all its targets. Choose $Y$ uniformly among the common predecessors of the combined list. The map from $p$ to the law of $Y$ is continuous. A label whose mass tends to zero contributes at most that mass in each group, regardless of its conditional probabilities. Brouwer's theorem supplies a fixed point, which we use as $p$. Give $Y$ its label $V$ by the same channel using fresh randomness.

For each group $b$ of size $j$ let $P_b$ be the actual joint law of $(V,G_b)$, $Q_b$ the product of its marginals and $I_b=D(P_b\Vert Q_b)$. By independence of the groups and the information chain rule,
$$
 \sum_b I(Y;G_b)\le H(p)-\ln m_0,
 \qquad \sum_b I_b\le I(V;(G_b)_b)\le I.                               \tag{3}
$$
Put $A(y,x)=(1+S(y,x))/2$ and
$$
            K_j=2^j\mathbb E_{y\sim q_i}\prod_{a=1}^j A(y,X_a)
                     \qquad (V=i).
$$
Since $Y$ beats every target in $G_b$, the conditional law of $Y$ given $(V,G_b)$ is supported on a set of $q_i$-mass at most $2^{-j}K_j$. The diagonal value $1/2$ can only enlarge this bound. Comparing to $q_i$ gives
$$
 I(Y;G_b)=I_b+I(Y;G_b\mid V)
       \ \ge\ I_b+j\ln2-\mathbb E_{P_b}\ln K_j.                       \tag{4}
$$
In particular $K_j>0$ under $P_b$. For any $Z>0$ under $P_b$ and nonnegative under $Q_b$,
$$
 \mathbb E_{P_b}\ln Z\le
             \frac{I_b+\ln\mathbb E_{Q_b}Z^\lambda}{\lambda}
                   \quad(\lambda>0)                                   \tag{5}
$$
by comparison with the probability proportional to $Z^\lambda Q_b$.

## Proof of Theorem 1

Use $k$ pairs and $t-2k$ singletons. Write $h_j=\mathbb E_{Q_b}(\sqrt{K_j}-1)^2$ for a group of size $j$, using the product sampling rule to define it also for unused sizes. Take $\lambda=1/(1+\alpha)$. For $z\ge0$, convexity in the exponent between $1/2$ and $1$ yields
$$
         (z^\lambda-1)/\lambda\le z-1-\alpha(\sqrt z-1)^2 .
$$
Apply (5) with $Z=K_j$ and $\ln u\le u-1$ in (4), then sum using (3). This gives
$$
 D(p)+\sum_j n_j\big(1-\mathbb E_{Q_b} K_j+\alpha h_j\big)
                              \le B+\alpha I .                         \tag{6}
$$
In expectations over the product laws, take $i,l$ independently from $w$, $Y\sim q_i$ and $X,X'\sim q_l$ independently given these labels. Write
$$
 s(X)=\mathbb E_{Y\sim q_i}S(Y,X),\qquad
 r(Y)=\mathbb E_{X\sim q_l}S(Y,X),\qquad
 c(X,X')=\mathbb E_{Y\sim q_i}S(Y,X)S(Y,X').
$$
By antisymmetry, $\mathbb E r=\mathbb E s=0$ and $\mathbb E r^2=\mathbb E s^2=:u$. Thus $\mathbb E K_1=1$, $\mathbb E K_2=\mathbb E(1+r)^2=1+u$, and $u\le(1+\sqrt2)^2 h_1\le6h_1$. Equation (6) implies
$$
 D(p)+2k h_1+\alpha k h_2\le B+\alpha I,
$$
since $\alpha(t-2k)-6k\ge 2k$.

Finally $K_2-1=s(X)+s(X')+c(X,X')$. We have
$$
 \mathbb E(s(X)+s(X'))^2\ge2u,
 \qquad
 |\mathbb E c(X,X') s(X)|
 = |\mathbb E S(Y,X)s(X)r(Y)|\le u
$$
by conditional independence and Cauchy–Schwarz. Therefore
$$
              C=\mathbb E c^2\le \mathbb E(K_2-1)^2+2u
                                   \le9h_2+12h_1
$$
as $K_2\le4$. This proves (1).

## Which profiles work for every matrix?

Consider two finite probability spaces $(Y,p)$ and $(X,q)$ with positive masses, a matrix $A(y,x)\in[0,1]$ and $B_*(x,y)=1-A(y,x)$. Let $a_j\ge0$ satisfy $\sum_{j\ge1}j a_j=1$. Put
$$
 F_a(A)=\sum_{j\ge1}a_j\mathbb E_{X_1,\ldots,X_j\sim q}
         \ln\left(2^j\mathbb E_{Y\sim p}\prod_{b=1}^j A(Y,X_b)\right).
$$
All draws are independent. The positive part is summable. We allow $-\infty$ and omit zero coefficients.

**Theorem 2.** The inequality $F_a(A)+F_a(B_*)\le0$ holds for every such matrix and pair of laws if and only if
$$
                 \sum_{j\ge1}a_j(1-r^j)\ge\ln(2-r)
                            \qquad(0\le r<2).                          \tag{7}
$$
In particular $a_j=1/(j2^j)$ is feasible by the logarithmic series. It minimizes $\sum a_j$ and simultaneously every sum on the left of (7), including $\sum a_j(1-4^{-j})=\ln(7/4)$.

For necessity take $X$ a singleton and $2A(Y,X)$ equal to $r$ with probability $\epsilon$, one otherwise. The inequality becomes
$$
 \sum_j a_j\ln(1+\epsilon(r^j-1))+\epsilon\ln(2-r)\le0.
$$
Divide by $\epsilon$ and let $\epsilon$ decrease to zero. Use Fatou's lemma for $r\ge1$ and dominated convergence for $r<1$, since for $\epsilon\le1/2$ each log divided by $\epsilon$ is then between $-2$ and zero.

For sufficiency we first construct positive multipliers $w(x),v(y)$ satisfying
$$
 w=\frac{1}{2-2B_*v},\qquad v=\frac{1}{2-2Aw},\qquad
                 \mathbb E_q w\le1,\quad \mathbb E_p v\le1.           \tag{8}
$$
Here $Aw(y)=\mathbb E_q A(y,X)w(X)$ and $B_*v$ is defined similarly. For entries strictly between zero and one, maximize
$$
           \mathbb E_q\ln w+\mathbb E_p\ln(B_*^T w)
                      \quad\text{subject to }\mathbb E_q w=1,
$$
where $B_*^T w=1-Aw$ on the constraint. A maximizer exists in the interior since $B_*^Tw$ stays positive and a vanishing $w(x)$ sends the objective to $-\infty$. The equations are
$$
                    1/w+B_*(1/(B_*^T w))=2.
$$
Multiplying by $w$ and averaging gives the multiplier two. With $v=1/(2B_*^Tw)$ this solves the two equations with $\mathbb E_q w=1$. Interchanging the roles gives another solution with $\mathbb E_p v=1$. Iterating the two right sides of (8) simultaneously from zero is monotone and bounded above by both solutions, so its limit satisfies (8). For entries at the endpoints approximate by interior matrices. The mean bounds give compactness because all masses are positive. Take a subsequential limit in the equations after clearing denominators. In every case $w,v\ge1/2$ and $2Aw,2B_*v<2$.

Put $Z_j=2^j\mathbb E_Y\prod_{b=1}^j [A(Y,X_b)w(X_b)]$. By (7), (8) and $\ln z\le z-1$,
$$
 F_a(A)\le-\mathbb E_q\ln w+\sum_j a_j\big(\mathbb E_p(2Aw)^j-1\big)
          \le-\mathbb E_q\ln w+\mathbb E_p\ln v .
$$
The reverse bound for $B_*$ cancels the last expression. This proves Theorem 2.

## A tournament tested with the full logarithmic profile

In the sampling experiment take $n_j=\lfloor t/(j2^j)\rfloor$ for $j\ge2$ and fill with singletons to reach $t$ targets. Use a fixed point $p$ for these group sizes. For each pair $(i,l)$ apply (8) to the matrix of $A$ on $q_i\times q_l$, with the row law $q_i$ and column law $q_l$. Use $w_{il}$ for the column multiplier, now distinct from the label masses $w_i$. Use the minimal solution given by monotone iteration. The same iteration works directly at endpoints once (8) has a solution. It respects reversal, so $v_{il}=w_{li}$, also when the two labels coincide.

For each group $b$ of size $j$, use
$$
 Z_j=K_j\prod_{a=1}^j w_{il}(X_a),\qquad
                d_j=\mathbb E_{Q_b}(\sqrt{Z_j}-1)^2 .
$$

**Theorem 3.** For $0<\theta\le1/4$,
$$
 D(p)+\sum_j n_j d_j\le B+(1+1/\theta)I+2\theta t .                   \tag{9}
$$
Thus the cost in addition to $B$ is $O(\sqrt{tI}+I)$ by taking $\theta=\min(1/4,\sqrt{I/(2t)})$ or a limit at zero. For $S_n$ with $M=2^{n+o(n)}$ and $\ln m=o(n)$ this gives $H(p)=\ln M-o(n)$ and $d_j=o(1)$ for every fixed $j$. For such $j$ the unweighted $K_j$ also tends to one in probability under the product law.

To prove (9), write $f_b=\sum_{a=1}^j\ln w_{il}(X_a)$. Apply (5) with $Z_j$ and $\lambda=1/2$ in (4). The result is
$$
 I(Y;G_b)\ge j\ln2-I_b+1-\mathbb E_{Q_b} Z_j+d_j+\mathbb E_{P_b}f_b .
$$
For each ordered label pair set $R=2Aw_{il}$. Since $R^j-1\ge j(R-1)$, replacing any fraction of the non-singleton groups by the corresponding number of singletons cannot increase the sum of the expected excesses. Thus
$$
 \sum_j n_j(\mathbb E_{Q_b}Z_j-1)
   \le t\sum_{i,l}w_i w_l\mathbb E_{q_i}\sum_{j\ge1}\frac{R^j-1}{j2^j}
   =t\sum_{i,l}w_i w_l\mathbb E_{q_i}\ln v_{il}
   =\sum_b\mathbb E_{Q_b} f_b.
$$
The last step uses reversal and $\sum_j j n_j=t$.

Finally $f_b\ge-j\ln2$ and $\mathbb E_{Q_b}f_b^2\le j^2$ since $(\ln z)^2\le z$ for $z\ge1/2$ and $\mathbb E_{q_l}w_{il}\le1$. Taylor's inequality for $e^{-\theta f_b}$ and $\ln u\le u-1$ give
$$
 \ln\mathbb E_{Q_b} e^{-\theta f_b}
        \le-\theta\mathbb E_{Q_b}f_b+\theta^2 j^2 2^{\theta j}/2.
$$
Comparing $P_b$ with the tilted law yields
$$
 \mathbb E_{P_b}f_b\ge\mathbb E_{Q_b}f_b-I_b/\theta-\theta j^2 2^{\theta j}/2.
$$
Since $j^2 2^{\theta j}\ge j 2^\theta$, the same rounding argument gives
$$
           \sum_j n_j j^2 2^{\theta j}
             \le t\sum_{j\ge1}j(2^{\theta-1})^j\le4t
$$
using $2^{-3/4}<3/5$. Summing and applying (3) proves (9).

To remove the weights in the convergence statement, write $W=w_{il}(X)$ under the product law for singletons. We have $\mathbb E W\le1$, $\mathbb E K_1=1$ by antisymmetry, and $\mathbb E\sqrt{WK_1}\to1$ since $d_1=o(1)$. Thus $\mathbb E(\sqrt W-\sqrt{K_1})^2\to0$. Together with $\sqrt{WK_1}\to1$ in probability this gives $W\to1$ in probability. Each factor in the product for a fixed group size has the same marginal, so $Z_j\to1$ implies $K_j\to1$ in probability.

## Finite checks

Run `make profile` with Python 3.10+ for [the output](profile.txt). The [program](profile.py) tests the moment calculations and the complementary multipliers, including sampling examples for the seven-player Paley tournament. The asymptotic arguments do not depend on these numerical checks.

OpenAI Codex (GPT-6) developed and drafted this argument under the submitter's direction.
