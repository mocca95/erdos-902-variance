# Opponent classes and Poisson counts in Schütte tournaments

Tony Montero Canete · 28 December 2026 · [Erdős problem 902](https://erdosproblemaday.com/problem/902)

A tournament of order $M\ge n$ has $S_n$ if every $n$ players have a common predecessor, a player beating all of them. We give an obstruction to constructions using small alphabets that may depend on the pair of teams. For example, with polynomially many teams of $2^n$ players each, a bounded alphabet between each pair forces order $\Omega(n^2 2^n/\ln n)$. The unrestricted order problem remains open.

The predictor first learns a label of one player. This specifies how to classify the opponent. The predictor then sees the full identity of the first player and only the class of the opponent. We bound how many classes are needed to predict a game with an advantage over chance. Unlike the [list bound](coding.md), we charge nothing for the choice of a prediction on each class after learning the identity. The key constraint concerns fluctuations of the number of sampled opponents in a class. A mixture can have the correct mean and still fail the test on the second moment.

## Statement

Let $n\ge2$ and assume $S_n$. Use natural logarithms and set
$$
 t=n-1,\qquad \mu=t/2,\qquad
 B=\ln\frac{M}{(n+1)2^t},\qquad \eta=-\ln\Pr(\operatorname{Pois}(\mu)\le t).
$$
Here $B\ge0$ and $\eta=e^{-\Omega(n)}$ by the elementary predecessor bound below and the Poisson tail estimate.

There is one probability law $p$ on players for which the following holds. Draw $Y$ and $X$ independently from $p$. Send a finite label $U$ according to any channel from $Y$. For each label $u$ classify $X$ into $d_u$ possible classes, by any channel depending only on $u,X$. All randomizations use fresh randomness. For a class $c$ of positive conditional probability put
$$
 \begin{split}
 v_{uc}&=\Pr(C=c\mid U=u),\\
 a_{yuc}&=\Pr(y\to X\mid U=u,C=c),\\
 b_{uc}&=\mathbb E[(2a_{Yuc}-1)^2\mid U=u],\qquad z_{uc}=\mu v_{uc} b_{uc}.
 \end{split}
$$
A player does not beat itself. Zero probability classes are omitted.

**Theorem.** With $K_0=10^7$,
$$
 \mathbb E\sum_c \frac{z_{Uc}^2}{1+z_{Uc}}
              \le K_0\big(B+I(Y;U)+2\eta\big).                         \tag{1}
$$
In particular, for $0\le\epsilon\le1/2$, if some rule using $Y,U,C$ predicts $\mathbf1_{\{Y\to X\}}$ with probability at least $1/2+\epsilon$, then
$$
 (\mathbb E d_U+\mu)\big(B+I(Y;U)+2\eta\big)
             \ge 16\epsilon^4\mu^2/K_0 .                               \tag{2}
$$
Indeed, the best prediction in a class has advantage $|2a_{yuc}-1|/2$. By Cauchy–Schwarz, $\mathbb E\sum_c z_{Uc}\ge4\mu\epsilon^2$. Apply Cauchy–Schwarz again with factors $z/\sqrt{1+z}$ and $\sqrt{1+z}$ and use $\mathbb E\sum_c z_{Uc}\le\mu$.

## Teams and tags

Suppose there are $m\le n^{O(1)}$ teams of at most $C_0 2^n$ players each for a constant $C_0$. For each ordered pair of distinct teams $(i,j)$, split the players of $j$ into at most $K$ classes so that each player of $i$ has a constant outcome on each class. The classes in $j$ can be different for every $i$. Games inside teams are arbitrary. Then
$$
                             mK=\Omega(n^2/\ln n).                       \tag{3}
$$

To see this, the law constructed below has $H(p)\ge t\ln2+\ln(n+1)$. Write $w_i$ for the mass of team $i$ and $w_*=\max_i w_i$. Grouping the heaviest team separately gives
$$
 n\ln2+\ln n-O(1)\le H(p)\le \ln2+\ln(C_0 2^n)+(1-w_*)\ln m.
$$
Hence $1-w_*$ is bounded below by a positive constant. Use the team of $Y$ as label and classify the opponent by its own team and the indicated class, spending just one class for the label team. Predict perfectly on cross games and toss a fair coin otherwise. The advantage $(1-\sum_i w_i^2)/2$ is bounded below. Now $\mathbb E d_U\le1+(m-1)K$ and $I(Y;U)+B=O(\ln n)$, proving (3). The same proof allows prediction errors on cross games as long as the weighted advantage stays bounded below.

For a variant of the [hyperplane construction](hyperplanes.md), suppose the total number $s$ of main tags is polynomial, each tag has $2^n$ players, and each team has at most $O(n^{1-\delta})$ tags for fixed $0<\delta\le1$. Allow one extra population of $O(n^{1-\delta}2^n)$ reserves. If games between different main teams use the two tags and a difference of two evaluations in a field of size $q$, where each evaluation uses the player's vector and the opposing team, then
$$
                              sq=\Omega(n^2/\ln n).                     \tag{4}
$$
Indeed, reveal the team of $Y$, treating the reserves as a separate team. For $Y$ on a main team, classify opponents on other main teams by tag and evaluation against that team, using at most $sq$ classes. Reserve opponents and the label team can share one extra class. For a reserve label use a single class. Predict only across distinct main teams and randomize elsewhere. Write $w_R$ for the mass of reserves and $w_*$ for the largest mass of a main team. Apply the entropy estimate to the union of the reserves and a heaviest main team as one exceptional set of size $O(n^{1-\delta}2^n)$. It gives $1-w_R-w_*=\Omega(1)$ because the whole population has size $2^n n^{O(1)}$. The mass of ordered pairs in different main teams is at least $(1-w_R)(1-w_R-w_*)$, giving a positive advantage. Thus (2) proves (4). In particular a bounded field requires $\Omega(n^2 2^n/\ln n)$ main players in this variant. The tags used in the linked construction have size $q^d=2^{.407n+O(1)}$ and there are exponentially many of them. Estimate (4) concerns the proposed change of scale.

## The sampling law

Every $t$ targets have at least $n+1$ predecessors. Otherwise append a player beating all the predecessors by $S_n$ and padding, leaving none. Shorter lists, including repetitions, have the same guarantee. Greedy halving of the current set of predecessors by a target of maximum outdegree in it gives $M\ge(n+1)2^t$.

Use the [fixed point sampling law](strategy.tex) with $t$ draws. Generate independent $X_1,\ldots,X_t$ with law $p$. Choose $Y$ uniformly among their common predecessors. The continuous map from the sampling law to the output law has a Brouwer fixed point, which we take as $p$. This experiment realizes the required marginal of $Y$. The opponent $X$ in the statement is a separate independent draw. Set $O_y=\{x:y\to x\}$, $a_y=p(O_y)$ and $Q_y=p(\cdot\mid O_y)$ on the positive support. There $a_y>0$.

For relative entropy $D$, the conditional density of the input tuple given $Y=y$ relative to $Q_y^{\otimes t}$ at a tuple of positive conditional probability equals $a_y^t/(p_y N)$ where $N$ is its number of common predecessors. Therefore
$$
 \mathbb E D(P_{X^t\mid Y}\|Q_Y^{\otimes t})
 =H(p)-\mathbb E\ln N+t\mathbb E\ln a_Y
 \le B+t\mathbb E\ln(2a_Y).                                             \tag{5}
$$
As $2\mathbb E a_Y=1-\sum p_y^2\le1$, nonnegativity in the equality gives $H(p)\ge\ln(n+1)+t\ln2$. For the first $\ell\le t$ inputs the expected divergence is at most $\ell/t$ times the left side in (5). Indeed given $Y$ the inputs are exchangeable, so by the entropy chain rule the conditional entropy per entry is nonincreasing with the length, and the expected log reference probability is linear in length.

## Two reference laws for the counts

Independently choose $L$ with law $\operatorname{Pois}(\mu)$ conditioned on $L\le t$ and let $N_x$ count occurrences of $x$ among the first $L$ inputs. Write $\mathbf N=(N_x)_x$. The product Poisson law of intensities $\mu p_x$ conditioned on total $L$ is multinomial. Thus
$$
 \mathbb E D(P_{\mathbf N\mid U}\|\otimes_x\operatorname{Pois}(\mu p_x))
     =\eta+I(\mathbf N;U)\le \eta+I(Y;U).
$$
We also have
$$
 \mathbb E D(P_{\mathbf N\mid Y}\|
       \otimes_x\operatorname{Pois}(2\mu p_x\mathbf1_{\{Y\to x\}}))
     \le\eta+B.
$$
First take reference intensities $\mu Q_Y(x)$. By conditioning on the total, using data processing and the prefix bound from (5), the expected cost is at most
$\eta+(\mathbb EL/t)(B+t\mathbb E\ln(2a_Y))$.
Changing the total reference intensity from $\mu$ to $2\mu a_Y$ adds
$\mu\mathbb E(2a_Y-1)-\mathbb EL\,\mathbb E\ln(2a_Y)$.
This proves the claim. The conditional law given $Y$ is unchanged by revealing $U$ as well.

For each $u$ mark every occurrence of $x$ independently using the opponent channel at $u,x$ and sum occurrences by class. Independent Poisson counts map to independent Poisson counts, by expanding their probability generating functions. The two reference means for class $c$ are $\lambda=\mu v_{uc}$ and $m_Y=2\lambda a_{Yuc}$. By data processing and subadditivity of entropy, the sum of the divergences of the individual counts is at most the original joint divergence against a product reference. Thus writing $T$ for the count of this class, and evaluating each term conditionally on $u$, the quantities
$$
 D_{uc}=D(P_T\|\operatorname{Pois}(\lambda))
             +\mathbb E D(P_{T\mid Y}\|\operatorname{Pois}(m_Y))
$$
satisfy $\mathbb E\sum_c D_{Uc}\le B+I(Y;U)+2\eta$.

## A single count

Suppress $u,c$ and write $d=D_{uc}$, $Q=\operatorname{Pois}(\lambda)$, $R_y=\operatorname{Pois}(m_y)$ and $R=\mathbb E R_Y$. Thus $0\le m_y\le2\lambda$. We prove
$$
 z:=\mathbb E(m_Y-\lambda)^2/\lambda=\mu v_{uc} b_{uc},
 \qquad z^2/(1+z)\le 10^7d.                                              \tag{6}
$$
This suffices for (1).

**Small means.** For $\lambda\le1$ the squared distance between the square roots of $Q$ and $R$ in counting measure is at most $2d$, by going through the square root of $P_T$, applying joint convexity of divergence and using $\|\sqrt P-\sqrt Q\|_2^2\le D(P\|Q)$. Put $F(k)=(k-\lambda)^2-k$. Under $\operatorname{Pois}(m)$ its first two moments are
$$
 (m-\lambda)^2,\qquad
 2m^2+4m(m-\lambda)^2+(m-\lambda)^4,
$$
by the factorial moments of Poisson variables. The second is at most $17\lambda^2$ for $0\le m\le2\lambda$. Hence
$$
 (\lambda z)^2=(\mathbb E_R F-\mathbb E_Q F)^2
 \le 2d\cdot 2(\mathbb E_Q F^2+\mathbb E_R F^2)\le136d\lambda^2
$$
by Cauchy–Schwarz. This proves (6) in this range.

**Large means.** Suppose $\lambda\ge1$. Write $f(k)=(\sqrt k-\sqrt\lambda)^2$ and $g(m)=\mathbb E_{\operatorname{Pois}(m)} f$. The second derivative of the Poisson expectation is the expectation of the second forward difference, by termwise differentiation of the exponential series. Therefore
$$
 g''(m)\ge\frac{\sqrt\lambda}{2(m+2)^{3/2}}\ge\frac1{16\lambda}
                       \qquad (0\le m\le 2\lambda).
$$
Indeed the second forward difference of $-\sqrt k$ is at least $1/(4(k+2)^{3/2})$ by integration of its second derivative, using continuity at zero. Apply Jensen's inequality.

For $Z\sim\operatorname{Pois}(m)$, put $V=\sqrt Z-\sqrt m$. The Poisson Chernoff bound and
$\phi(a,b)=a\ln(a/b)-a+b\ge(\sqrt a-\sqrt b)^2$ give
$\Pr(|V|\ge v)\le2e^{-v^2}$ for $v>0$, also true for $m=0$. In particular $\mathbb E V^4\le4$. The derivative at $\lambda$ is $\operatorname{Cov}_Q(f(Z),Z)/\lambda$, so $|g'(\lambda)|\le2/\sqrt\lambda$.

For any law $P$ of finite divergence $D_0$ to $\operatorname{Pois}(m)$,
$$
 |\mathbb E_P f-g(m)|
 \le 8\sqrt{D_0}+4D_0+24|\sqrt m-\sqrt\lambda|\sqrt{D_0}.              \tag{7}
$$
Here are details on the constants. For $W=V$ or $V^2$ and integer $j\ge2$,
$\mathbb E|W-\mathbb EW|^j\le 2^{j+1}j!$ by integrating the tail for $V^2$, using Cauchy–Schwarz for $V$, and centering. Thus $\ln\mathbb E e^{s(W-\mathbb EW)}\le16s^2$ for $|s|\le1/4$ by summing a geometric series. For $W=V$ the upper bound $32s^2$ works for all real $s$, since for $|s|\ge1/4$ the log moment is at most $s^2/2+\sqrt2|s|+\ln3$ by $\mathbb E e^{V^2/2}\le3$. The entropy inequality $s\mathbb E_P(W-\mathbb EW)\le D_0+\ln\mathbb E e^{s(W-\mathbb EW)}$ follows by comparison with the exponentially tilted law. Apply both signs, optimizing for $V$, and taking $|s|=\min(1,\sqrt{D_0})/4$ for $V^2$, with the zero-divergence case immediate. The errors in the two expectations are at most $12\sqrt{D_0}$ and $8\sqrt{D_0}+4D_0$ respectively. Expanding $f$ proves (7).

The divergence of a law of mean $a$ to $\operatorname{Pois}(b)$ is at least $\phi(a,b)$ by subtracting its divergence to $\operatorname{Pois}(a)$, taking $\phi(0,b)=b$ including $\phi(0,0)=0$ (if $b=0$, finite divergence forces $a=0$). Thus
$$
 |\mathbb E m_Y-\lambda|\le5\sqrt{\lambda d}+2d.
$$
Indeed, the difference between $a$ and $b$ is at most $2\sqrt{b\phi(a,b)}+\phi(a,b)$ in absolute value. Compare the mean of $T$ to $\lambda$, then its conditional means to $m_Y$, using $m_Y\le 2\lambda$ and Cauchy–Schwarz.

Taylor's lower bound for $g$ now gives
$$
 \mathbb E g(m_Y)-g(\lambda)\ge z/32-10\sqrt d-4d .
$$
On the other hand (7) applied to the two terms in $d$, comparing through the actual expectation of $f(T)$, gives an upper bound $16\sqrt d+4d+24\sqrt{zd}$. Here $\mathbb E(\sqrt{m_Y}-\sqrt\lambda)^2\le z$. Use $24\sqrt{zd}\le z/64+9216d$ to obtain
$$
 z\le1664\sqrt d+590336d .
$$
If $d\le10^{-6}$ this gives $z^2\le10^7d$. Otherwise it gives $z\le10^7d$. This proves (6) and completes the proof.

## Finite checks

The proof of (1) and (2) also works whenever $1\le t\le M$ and every $t$ targets have at least $m_0\ge1$ predecessors, using $B=\ln(M/(m_0 2^t))$ and $H(p)\ge t\ln2+\ln m_0$. Only the lower bound on $N$ in (5) changes.

Run `python3 counts.py` for the [program](counts.py) and [recorded output](counts.txt). It enumerates the stationary experiment with $t=2$, $m_0=1$ on the seven-player Paley tournament, using this multiplicity version since this tournament does not have $S_3$. It compares both joint divergences, their projections onto classes and the count statistic for three labels, with deterministic and randomized classification. A separate grid of 288 cases checks the single-count estimates for small and large reference means on finite count laws. The numerical tests are independent of the proof.

OpenAI Codex (GPT-6) developed and drafted this argument under the submitter's direction.
