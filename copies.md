# How much must the copies change in a Schütte tournament?

Tony Montero Canete · 30 December 2026 · [Erdős problem 902](https://erdosproblemaday.com/problem/902)

These estimates concern an arbitrary approximation to a tournament by a smaller one. They do not determine the least order of a tournament with property $S_n$.

Suppose $n\ge2$ and every $n$ players of a tournament of order $M\ge n$ have a common predecessor. Put
$$
 t=n-1,\qquad B=\ln\frac{M}{(n+1)2^t}.
$$
Every list of $t$ players has at least $n+1$ predecessors. Otherwise one more target beating all the predecessors would leave none, by padding to $n$ targets. Greedily appending a target of maximum outdegree among the predecessors at each step at least halves the surviving population. Hence $B\ge0$. Use natural logarithms and write $H$ for binary entropy, $D$ for relative entropy between Bernoulli laws and $I$ for mutual information.

Partition the players into $m$ classes. For an ordered pair $(y,x)$ of players, predict whether $y$ beats $x$ using just their classes. Between classes $i,j$ allow a win probability $p_{ij}$ for the first player, where $p_{ij}+p_{ji}=1$ for every $i,j$. Thus each same-class prediction uses probability $1/2$. Complete the true game on the diagonal by an independent fair coin. Use fresh independent randomness in a prediction. For a law $v$ on the players let $\delta_v$ be the probability of prediction error on two independent draws from $v$.

For example, after duplicating each player of a tournament $a$ times take the original games as deterministic predictions between classes. Then
$$
      \delta_u=\frac{2F}{M^2}+\frac1{2m}
$$
where $u$ is uniform and $F$ counts unordered games between distinct classes whose outcomes differ from the original games. Here $M=ma$. There is no assumption on dependence among changes or on the order in which they are made.

## Finite inequalities

There is a single law $p$, independent of the partition and predictions, with $\ln M-\mathcal H(p)\le B$, where $\mathcal H$ denotes Shannon entropy. For every such prediction there is an $e\in[0,1]$ satisfying
$$
       H(e)\ge \ln2-\frac{\ln m}{t},
       \qquad D(e\|\delta_p)\le\frac Bt.                        \tag{1}
$$
For the **uniform** law use
$$
   c=\max_y\frac{2d^+(y)+1}{M}\ge1,\qquad
   L=e^B c^t,\qquad c_*=\max(c,2-e^{-B/t}).
$$
There exist $e,w\in[0,1]$ with
$$
 \begin{split}
    H(e)&\ge\ln2-\frac{\ln m}{t}-\ln(c_*+L\delta_u),\\
    D(e\|w)&\le B/t+\ln c,\qquad
    w\le L e^{B/t}\delta_u.                                      \tag{2}
 \end{split}
$$

To see this, take a probability law $v$, draw $X_1,\ldots,X_t$ independently from it and take $Y$ uniformly among their common predecessors. Write $q$ for its marginal law. With $P$ the law of $(Y,X_1)$ and $Q=q\otimes v$, write $A$ for the true win indicator and $C$ for the class prediction, including the randomizations above. Under $P$ we have $A=1$ always. Under both laws the auxiliary coins have identical independent distributions. By independence of the inputs and exchangeability,
$$
  tI_P(Y;X_1)\le I_P(Y;X_1,\ldots,X_t)
   \le \mathcal H(q)-\ln(n+1)\le t\ln2+B.
$$
The first inequality follows by subadditivity of conditional entropy. Denote the class of $Y$ by $G$. The same first inequality for $G$ gives $t I_P(G;X_1)\le \ln m$.

Set
$$
    a=Q(A=1),\quad z=Q(C=1),\quad e=P(C=0),\quad w=Q(C=0\mid A=1).
$$
Here $a>0$ by absolute continuity. Applying data processing to the pair $(A,C)$ and then to $C$ alone gives
$$
 \begin{split}
    -\ln a+D(e\|w)&\le I_P(Y;X_1)\le \ln2+B/t,\\
    D(1-e\|z)&\le I_P(G;X_1)\le (\ln m)/t .
 \end{split}                                                     \tag{3}
$$
Indeed $C$ uses $G$ and the class of $X_1$. In particular $a\ge e^{-B/t}/2$.

Now choose a [Brouwer fixed point](strategy.tex) $v=p$ of the continuous map taking $v$ to $q$. Under $Q$ the two coordinates are identically distributed and independent. Consequently $a=z=1/2$ by antisymmetry and the fair diagonal. The probabilities of both types of error are equal, and $w=\delta_p$. Inequalities (3) give (1). The bound on $\mathcal H(p)$ follows from the same estimates and $I_P(Y;X_1)\ge\ln2$.

Instead set $v=u$. We have
$$
        q_y\le\frac1{n+1}\left(\frac{d^+(y)}M\right)^t\le\frac L M.
$$
Thus $Q$ has density at most $L$ relative to $u\otimes u$. Each type of error has probability $\delta_u/2$ under $u\otimes u$, hence probability at most $L\delta_u/2$ under $Q$. This gives
$$
    aw\le L\delta_u/2,\qquad |z-a|\le L\delta_u/2,\qquad
    e^{-B/t}/2\le a\le c/2 .
$$
It follows that $2\max(z,1-z)\le c_*+L\delta_u$. Apply (3) and $D(1-e\|z)\ge-H(e)-\ln\max(z,1-z)$ to obtain (2).

## Consequences when the number of copies grows

Assume $m<2^t$ and put $r=H^{-1}(\ln2-(\ln m)/t)$ on the increasing branch of binary entropy. If $B=o(tr)$ then
$$
                     \delta_p\ge(1-o(1))r .                       \tag{4}
$$
Indeed $e\ge r$ in (1). For $0<w\le e$,
$$
                 D(e\|w)\ge e\big(\ln(e/w)-1+w/e\big)
$$
by $x\ln(x/y)\ge x-y$ applied to the other atom. A fixed proportional saving in $\delta_p$ is therefore impossible. The case $w=0<e$ has infinite divergence.

For the uniform law, let $r=o(1)$ and $B+t\ln c=o(tr)$. Then
$$
                      L\delta_u\ge(1-o(1))r.                     \tag{5}
$$
We can assume $L\delta_u\le r$, in which case $\ln(c_*+L\delta_u)=O(r)=o(H(r))$. Consequently (2) forces $e\ge(1-o(1))r$, since $H(\alpha r)/H(r)\to\alpha$ for fixed $0<\alpha<1$. The same divergence argument gives $w\ge(1-o(1))r$, proving (5).

In particular, suppose $M=O(n2^n)$, $m=M/2^k$, $\ln n=o(k)$ and $k=o(n)$. Then
$$
   \ln2-\frac{\ln m}t=(1+o(1))\frac{k\ln2}{n},
   \qquad
   r=(1+o(1))\frac{k\ln2}{n\ln(n/k)} .
$$
The last estimate follows from $H(s)\sim s\ln(1/s)$ as $s\to0$. Thus $tr\to\infty$ and (4) applies. If in addition $\Delta^+\le(1/2+O(1/n))M$, then $L=O(1)$ and (5) applies with $1/m=o(r)$. Hence after replacing each player by $2^k$ copies, at least an order $k/(n\ln(n/k))$ fraction of the cross games must change. This conclusion requires no property of the original tournament.

## A bound for the mass of each ball of rows

We can condition in both directions. An individual row of appreciable probability restricts the targets it can beat. A set of similar rows restricts the same targets, so independence of the inputs limits the total probability of such a set. The centers below may be arbitrary subsets of the player set. They need not be rows of the tournament.

Write $O_y$ for the strict outneighborhood of $y$ and $U\triangle V$ for symmetric difference. Let $r=r_n>0$ tend to zero with $B+1=o(tr)$. For the law $p$ of (1) there are subsets $J$ with $p(J)=1-o(1)$ and the following property. Uniformly on $J$ one has $p(O_y)=1/2+o(r)$. For every fixed $\alpha\ge0$, uniformly over all subsets $R$,
$$
 p\{y\in J: p(O_y\setminus R)\le\alpha r/2\}
 \le \exp\big(-t\ln2+(\alpha+o(1))tH(r)\big)                         \tag{6}
$$
provided $p(R)\le1/2+\epsilon_n r$, where $\epsilon_n\to0$ is any fixed sequence. The same estimate holds for
$$
             p\{y\in J:p(O_y\triangle R)\le\alpha r\}               \tag{7}
$$
if $|p(R)-1/2|\le\epsilon_n r$, in particular for centers $R=O_z$ with $z\in J$. In (6) and (7), the $o(1)$ does not depend on the center. One can choose the sequence $\epsilon_n$ after constructing $J$.

For a **uniform** version assume in addition $t\ln c=o(tr)$. There are subsets $J$ with $u(J)\ge(1-o(1))/L$ and the same conclusions (6) and (7) for $u$ everywhere in place of $p$. In this case only the players in $J$ are counted. The subset has size at least a constant fraction of $M$ if $B+t\ln c=O(1)$.

For example, set $m<2^t$ and $r=H^{-1}(\ln2-(\ln m)/t)$ as in (4), assuming $r\to0$ and $B+1=o(tr)$. Any union of $m$ balls as in (7) of radius $\alpha r$, with fixed $\alpha<1$, covers at most
$$
                 \exp\big(-(1-\alpha+o(1))tH(r)\big)
$$
of the original $p$-mass in $J$. Taking centers in $J$ greedily therefore gives more than $m$ rows in $J$ with pairwise distances greater than $\alpha r$. In the uniform version the same conclusion follows from $L=\exp(o(tr))$.

### Proof

Use the preceding experiment. In the first case $v=q=p$. In the uniform case $v=u$ and $q\le Lu$. Sums and conditional laws indexed by $y$ below use only $q_y>0$. Write $a_y=v(O_y)$ and use $\mathcal D$ for relative entropy of arbitrary laws. Since $\Pr(Y=y\mid X_1,\dots,X_t)\le1/(n+1)$, the list law given $Y=y$ has density at most $1/((n+1)q_y)$ relative to $v^{\otimes t}$ for every $q_y>0$. Exchangeability and subadditivity of conditional entropy at this fixed value of $Y$ give
$$
  -\ln a_y
  +\mathcal D(P_{X_1\mid Y=y}\|v(\cdot\mid O_y))
  =\mathcal D(P_{X_1\mid Y=y}\|v)
  \le t^{-1}\ln\frac1{(n+1)q_y}.                                  \tag{8}
$$
In the first case we have
$$
     \sum_y p_y(-\ln(2a_y))_+\le \frac{B+1/e_{\rm nat}}{t},
          \qquad e_{\rm nat}=\exp(1).
$$
Indeed, the positive part is at most $(B+(-\ln(Mp_y))_+)/t$ by (8), and $x(-\ln x)_+\le1/e_{\rm nat}$ for $x>0$. Since $\sum p_y a_y\le1/2$ by antisymmetry and $(1-2a_y)_+\le(-\ln(2a_y))_+$, it follows that $\sum p_y |a_y-1/2|\le(B+1/e_{\rm nat})/t=o(r)$. There is thus a set of $p$-mass $1-o(1)$ on which $a_y=1/2+o(r)$ uniformly, by Markov's inequality.

Choose $h\to\infty$ with $h=o(tr)$. In both cases exclude all $y$ with $Mq_y<e^{-h}$, losing at most $e^{-h}$ of the $q$-mass. In the uniform case the remaining players have $a_y\le c/2=1/2+o(r)$, and (8) gives $a_y\ge e^{-(B+h)/t}/2=1/2-o(r)$. Thus in either case the retained set $J$ has $q(J)=1-o(1)$ and uniformly on it
$$
  a_y=1/2+o(r),\qquad
  \mathcal D(P_{X_1\mid Y=y}\|v(\cdot\mid O_y))=o(r).
$$

Take the set $A$ of rows in $J$ with $v(O_y\setminus R)\le\alpha r/2$ and let $s=q(A)$. Suppose $s>0$. Under $v(\cdot\mid O_y)$ the probability of missing $R$ for each such $y$ is at most $(\alpha+o(1))r$. Under $P_{X_1\mid Y=y}$ this probability is still at most $(\alpha+o(1))r$, by data processing and the Bernoulli divergence bound used in (4). In particular this holds when $\alpha=0$. Averaging over $y$ gives
$$
                     P(X_1\notin R\mid Y\in A)\le(\alpha+o(1))r.
$$
The list law conditional on $Y\in A$ has density at most $1/s$ relative to $v^{\otimes t}$. Applying the entropy estimate again and projecting to membership in $R$ gives
$$
 \begin{split}
 -\ln s &\ge t\,\mathcal D(P_{X_1\mid Y\in A}\|v)\\
        &\ge t\big(\ln2-H((\alpha+o(1))r)-o(r)\big)
         = t\big(\ln2-(\alpha+o(1))H(r)\big).
 \end{split}
$$
For the second inequality, the Bernoulli divergence with first parameter the probability of hitting $R$ decreases as the second parameter increases up to the first. Use $1/2+\epsilon_n r$ in the second parameter. This proves (6), since $s=p(A)$ in the first case and $u(A)\le e^h s$ in the uniform case. Finally
$$
       2v(O_y\setminus R)=v(O_y\triangle R)+a_y-v(R).
$$
Thus the same proof with $\alpha+o(1)$ in place of $\alpha$ gives (7).

## Errors under uniform sampling, with no degree bound

The preceding uniform bounds involve $c$, a measure of the maximum score. We now remove that dependence, at the cost of a weaker conclusion. We also allow more information about the opponent. A prediction of the game with $y$ as the first player may depend on a message $G(y)$ with at most $m$ values and on the **entire** second player $x$. We allow random predictions from those data alone. Let $\delta$ be the error probability under $u\otimes u$ with an independent fair game on the diagonal. Set
$$
                 d=t\ln2-\ln m.
$$

**Theorem.** Suppose $d\to\infty$, $d=o(t)$ and $1+B=o(d)$. Then
$$
               \ln(1/\delta)\le (B+o(1+B))\frac{t\ln2}{d}.             \tag{9}
$$
In particular this applies with bounded $B$ and $m=M/2^k$, $\ln n=o(k)$, $k=o(n)$. Then $\delta\ge\exp(-(B+o(1+B))n/k)$, even for an arbitrary starting tournament and arbitrary changes after making $2^k$ copies per player. In the copy example the quantity $1/(2m)$ in the error is negligible. The estimate can be weak when $n/k$ is large.

**Proof.** Write $P$ for the joint law with independent targets of the fixed point law $p$ and a uniform common predecessor $Y$. Write $X=X_1$ and $P_y$ for the law of $X$ given $Y=y$. Put $O_y=\{x:y\to x\}$ and $a_y=p(O_y)$. Write $D$ also for relative entropy of finite laws. Use (8) with $q=v=p$. The expectation of its left side is at most $\ln2+B/t$. Since $\sum p_y a_y\le 1/2$, the mean of the conditional divergence $D(P_y\|p(\cdot\mid O_y))$ is at most $B/t$. We also proved $\sum p_y|a_y-1/2|\le (B+1)/t$ there, and $D(p\|u)\le B$ in (1).

Fix a small constant $\epsilon>0$ and take $\eta=\epsilon(1+B)$. Suppose along a subsequence
$$
          \ln(1/\delta)>(B+4\eta)t\ln2/d .
$$
Put $h=d/(t\ln2)$ and let
$$
           S=\{x: Mp_x>\exp((B+\eta)/h)\},\qquad \sigma=p(S).
$$
By data processing, $\sigma(B+\eta)/h\le B+H(\sigma)$. First $\sigma=O_\epsilon(h)$, then $\sigma\le h(B+o(1+B))/(B+\eta)$. It follows that $\sigma\le(1-c_0)h$ for some fixed $c_0>0$. The following properties hold on a common set of rows of $p$-mass $1-o(1)$:
$$
 \begin{split}
      a_y&=1/2+o(h),\qquad D(P_y\|p(\cdot\mid O_y))=o(h),\\
      P_y(S)&=\sigma+o(h),\qquad p(S\mid O_y)=\sigma+o(h).
 \end{split}                                                       \tag{10}
$$
The first line follows by Markov's inequality and $1+B=o(th)$. For the second, the conditional mean of the fraction of targets in $S$ given $Y=y$ is $P_y(S)$. Its variance is at most $\sigma/t=o(h^2)$ by the variance of the unconditional fraction. Finally use data processing and $D(s\|v)\ge(\sqrt{s}-\sqrt v)^2$, from Jensen applied to the square root of the likelihood ratio. The errors in (10) can all be taken uniform over the chosen rows.

Restrict further to rows of density $Mp_y\le\exp(\eta/h)$. This loses mass $o(1)$ by $D(p\|u)\le B$. The sum over these rows, weighted by $p_y$, of their $p$-probability of prediction error on $X\notin S$ is at most
$$
                     2e^{(B+2\eta)/h}\delta\le 2e^{-2\eta/h}.
$$
For calculating a row's error here use $1_{O_y}$ as the true bit, so a tie can at worst double the fair-diagonal error. This accounts for the factor two. Thus on a set $R_0$ of mass $1-o(1)$ satisfying (10), for every row the joint probability of an error and $X\notin S$ is at most $e^{-\eta/h}$. Under $P_y$, the probability $b_y$ of predicting a loss outside $S$ satisfies $b_y=o(h^2)$ uniformly there. Indeed, relative to $p(\cdot\mid O_y)$ the probability $v$ of this event is at most $3e^{-\eta/h}$. Data processing in (10) and $D(b_y\|v)\ge b_y(\ln(b_y/v)-1)$ rule out $b_y\ge\epsilon h^2$ for every fixed $\epsilon>0$. Random predictions can be included as an independent coin in every comparison.

Some message selects a subset $R$ of $R_0$ with $s=p(R)\ge(1-o(1))/m$. Given $Y\in R$, let $P_R$ denote the law of $X$. The density of the conditional target list is at most $1/s$, so
$$
                  tD(P_R\|p)\le\ln(1/s)\le\ln m+o(1).
$$
Under $P_R$ the probability of $S$ is $\sigma+o(h)$ and that of a predicted loss outside $S$ is $o(h^2)$. Under $p$, the probability of a predicted win outside $S$ is $(1-\sigma)/2+o(h)$, by (10) and the prediction error bound for any row of $R$. The rule is identical for all such rows. Conditioning on $S^c$ and retaining only the predicted bit gives
$$
        D(P_R\|p)\ge P_R(S^c)D\big(o(h^2)\,\|\,1/2+o(h)\big)
             \ge (1-\sigma)\ln2-o(h)
                      \ge\ln2-(1-c_0)h\ln2-o(h).
$$
Here $H(o(h^2))=o(h)$. This contradicts the preceding upper bound since $(\ln m)/t=\ln2-h\ln2$. This proves (9) under the stated hypotheses.

## Finite checks

Run `make copies` with Python 3.10 or later for the [program](copies.py) and [output](copies.txt). For the Paley tournaments on 7 and 19 players and an irregular example on 8, the program constructs the exact joint law under uniform sampling. It checks the divergence inequalities of (3) in 981 tests of prediction rules and tests the conditional estimate after projection to a center for 3,009 nonempty balls. It uses integer powers to compare logarithms. The limiting statements use the proofs above.

OpenAI Codex (GPT-6) developed and drafted this argument under the submitter's direction.
