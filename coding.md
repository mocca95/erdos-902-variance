# Encoding the games against a group of players

Tony Montero Canete · 28 December 2026 · [Erdős problem 902](https://erdosproblemaday.com/problem/902)

A tournament of order $M\ge n$ has $S_n$ if every $n$ players have a common predecessor, a player beating them all. Write $\sigma_x(y)=1$ when $y$ beats $x$ and $0$ otherwise, including $y=x$.

One approach to a construction is to group potential winners into teams. After recording the team of each target, one might try to enumerate a short list of possible matrices of games against a chosen group of candidates. We give a lower bound for this enumeration even allowing some wrong entries. We use the [invariant sampling law](strategy.tex) and allocate the information in the team labels among individual players using independent Poisson reference variables. The allocation works simultaneously for every group in a set of players of mass tending to one.

## Statement

Use natural logarithms and let $h$ denote binary entropy, $D$ relative entropy and $D_{\rm Ber}$ relative entropy between Bernoulli laws. For $d\ge0$ put

$$
\psi(d)=\min_{\substack{0\le a,b\le1\\1-a+b\le2d}}
 D_{\rm Ber}\left(a\,\middle\|\,\frac{a+b}{2}\right).
$$

This function is nonincreasing and convex by mixing feasible pairs and using joint convexity. It is zero for $d\ge1/2$. For $0\le d\le1/2$,

$$
 \frac{(1-2d)^2}{2}\le\psi(d)\le\ln2-h(d),\qquad \psi(0)=\ln2 .
$$

Use Pinsker's inequality for the lower bound and $(a,b)=(1-d,d)$ for the upper bound. At zero the only feasible pair is $(1,0)$. Compactness and lower semicontinuity of divergence give right continuity there, so $\psi$ is uniformly continuous on $[0,\infty)$.

**Theorem.** Consider any sequence of $S_n$ tournaments with $M=2^{n+o(n)}$. There is a law $p$ on the players of each tournament with the following property. For any deterministic label $V=V(Y)$ of entropy $H(V)=o(n)$ when $Y\sim p$, there is a set $C\subseteq\operatorname{supp}p$ with $p(C)=1-o(1)$. For every nonempty $J\subseteq C$ write

$$
 \theta=p(J),\qquad L_J=\max(1,n\theta).
$$

Draw $Y_1,\ldots,Y_n$ independently from $p$. For each possible list of their labels, specify at most $K$ binary matrices $B$ indexed by $[n]\times J$. The error of a matrix is

$$
 d(B)=\frac{1}{n\theta}\sum_{i=1}^n\sum_{x\in J}p_x
     \mathbf 1_{\{B_{ix}\ne\sigma_x(Y_i)\}} .
$$

For each fixed $\delta>0$ there is $c_\delta>0$ such that for all large $n$, if $d\ge0$, $K\ge1$ and

$$
                 \ln K\le(\psi(d)-\delta)nL_J,                         \tag{1}
$$

the probability that any matrix specified for the observed labels has error at most $d$ is at most $\exp(-c_\delta n)$. The estimate is uniform over $J,d,K$ and the lists of matrices. In particular one may prepare such lists for $\exp(o(n))$ groups and choose among them after seeing the targets. The probability of any success is still exponentially small by a union bound.

The law $p$ is chosen before the labels. The set $C$ may depend on the label map. The choices of groups and of the map from labels to lists of matrices precede the draws. The choice of a matrix from a list may use all the draws.

## A common set of players for all groups

Given a law on the players, take $n$ independent draws $X_1,\ldots,X_n$ and select $Y$ uniformly among their common predecessors. Repeated entries are allowed by padding. The map from the sampling law to the law of $Y$ is continuous on the simplex. Take a Brouwer fixed point $p$ as in the [sampling argument](strategy.tex). Hereafter all $X_i$ and $Y$ have this marginal. Use $P$ for their joint law, also including any further observations specified below.

For $p_x>0$ set $b_x=P(Y\to x)$, positive since $Y$ beats $X_1$. Put

$$
 e_x=D(P_{Y\mid X_1=x}\|P_{Y\mid Y\to x}),\qquad
 g_x=D(P_{V\mid X_1=x}\|P_V).
$$

Independence of the draws and symmetry of the selection imply

$$
 n\sum_x p_x(-\ln b_x+e_x)=n I(Y;X_1)\le H(Y)\le\ln M,\qquad
 n\sum_x p_xg_x\le H(V).
$$

Indeed the information about all the independent draws is at least the sum of the individual informations. The identity uses the support of $P_{Y\mid X_1=x}$. Antisymmetry gives $\sum p_x b_x=(1-\sum p_x^2)/2$. Since $-\ln b\ge \ln2-2(b-1/2)+(b-1/2)^2/2$ for $0<b\le1$,

$$
          \sum_xp_x\big(e_x+g_x+(b_x-1/2)^2\big)=o(1).
$$

Let $N_x$ count the occurrences of $x$ among the $X_i$. Use the product reference $Q=\bigotimes_x Q_x$ with $Q_x=\operatorname{Pois}(np_x)$ on the support of $p$. The counts have law $Q$ conditioned on sum $n$. Order the support arbitrarily and set

$$
 c_x=\mathbb E D(P_{N_x\mid N_{<x},V}\|Q_x).
$$

The chain rule gives

$$
 \sum_xc_x=I(N;V)-\ln P(\operatorname{Pois}(n)=n)
           \le H(V)+O(\ln n)=o(n).
$$

For any $J$ the chain rule on $J$ and convexity on forgetting earlier coordinates outside $J$ yield

$$
           \mathbb E D(P_{N_J\mid V}\|Q_J)\le\sum_{x\in J} c_x.         \tag{2}
$$

By Markov's inequality we can choose $C$ of mass $1-o(1)$ on which $e_x,g_x,|b_x-1/2|$ and $c_x/(np_x)$ are all uniformly $o(1)$. For example, take a threshold tending to zero more slowly than the mean of their sum. On $C$, Pinsker and data processing give

$$
 \|P_{V\mid Y\to x}-P_V\|_{\rm TV}
    \le\sqrt{e_x/2}+\sqrt{g_x/2}=o(1).
$$

Thus $\mathbb E|P(Y\to x\mid V)-b_x|=o(1)$ by Bayes' formula. In particular $H(\sigma_x(Y)\mid V)=\ln2-o(1)$ uniformly there.

## One draw

Let $R$ be a vector of binary predictions for $(\sigma_x(Y))_{x\in J}$, generated by any randomized rule from $Y$ alone, with the label available. Write $d$ for its expected error with weights $p_x/\theta$. We prove

$$
                   I(Y;R\mid V)\ge L_J(\psi(d)-\eta_n)                \tag{3}
$$

with $\eta_n\to0$ independent of $J$ and the rule.

First, by conditional data processing and (2),

$$
\begin{aligned}
 I(Y;R\mid V)&\ge I(N_J;R\mid V)\\
 &=\mathbb E D(P_{N_J\mid R,V}\|Q_J)-\mathbb E D(P_{N_J\mid V}\|Q_J)\\
 &\ge n\sum_{x\in J}p_x D(P_{R,V\mid X_1=x}\|P_{R,V})-\sum_{x\in J}c_x .
\end{aligned}                                                         \tag{4}
$$

For the last step, among laws with the prescribed means the divergence to a product of Poisson laws is minimized by the product of Poisson laws with those means. Subtracting the two divergences gives the divergence to the new product, by the affine log likelihood ratio. Coordinates of mean zero are fixed at zero. By symmetry the mean of $N_x$ conditional on $(R,V)=z$ is

$$
       np_x\,u_x(z),\qquad u_x(z)=P((R,V)=z\mid X_1=x)/P((R,V)=z).
$$

The Poisson divergence is $np_x(u_x\ln u_x-u_x+1)$. Averaging proves (4).

Apply data processing to the bit $R_x$ in each divergence in (4), then joint convexity with weights $p_x/\theta$. Let $a,b$ be the weighted averages of $P(R_x=1\mid Y\to x)$ and $P(R_x=1\mid \sigma_x(Y)=0)$ respectively. The corresponding averages of $P(R_x=1\mid X_1=x)$ and $P(R_x=1)$ are $a+o(1)$ and $(a+b)/2+o(1)$ by Pinsker applied to $e_x$ and by $b_x=1/2+o(1)$. Also $d=(1-a+b)/2+o(1)$. The resulting binary divergence is at least $\psi(d)-o(1)$ uniformly. Indeed a sequence violating this by a fixed amount has a subsequence on which $a,b,d$ converge. The limiting pair is feasible at the limiting error, contradicting lower semicontinuity of divergence and continuity of $\psi$. Since $\sum_{x\in J}c_x=o(n\theta)$, this proves (3) when $n\theta\ge1$.

When $n\theta<1$ and $d\le1/2$, some bit has error at most $d$. For this $x$,

$$
 I(Y;R\mid V)\ge H(\sigma_x(Y)\mid V)-h(d)\ge\psi(d)-o(1)
$$

by bounding the entropy of the error bit. For $d>1/2$ nonnegativity suffices.

## Conditioning on success for the whole list

Let $A$ be the event of success, of positive probability $\exp(-\kappa n)$. Write $P^*$ for the law of $Y^n$ conditioned on $A$. Under $P^*$ choose the first successful matrix, with rows $R_i$. Write $V_i=V(Y_i)$. Then

$$
 \ln K\ge I_*(Y^n;R^n\mid V^n)
        \ge\sum_i I_*(Y_i;R_i\mid V_i)-\kappa n .                     \tag{5}
$$

The first inequality holds because the labels determine the list. For the second, the difference between $\sum_i H_*(Y_i\mid V_i)$ and $H_*(Y^n\mid V^n)$ is at most $\sum_i H_*(Y_i)-H_*(Y^n)$ since the labels are deterministic. This last quantity plus $\sum_i D(P^*_{Y_i}\|p)$ equals $D(P^*\|p^{\otimes n})=\kappa n$. Finally $H_*(Y^n\mid V^n,R^n)\le\sum_i H_*(Y_i\mid V_i,R_i)$.

Put $\epsilon_i=\|P^*_{Y_i}-p\|_{\rm TV}$. Their average is at most $s=\sqrt{\kappa/2}$ by Pinsker and Cauchy-Schwarz. Let $d_i$ be the expected error of row $i$ under $P^*$, so their average is at most $d$. We claim

$$
 I_*(Y_i;R_i\mid V_i)\ge L_J(\psi(d_i+\epsilon_i)-\eta_n)-2h(\epsilon_i).
                                                                         \tag{6}
$$

Split $P^*_{Y_i}$ and $p$ into their pointwise minimum, of mass $1-\epsilon_i$, and their respective remainders. For the first input law use the conditional rule $P^*_{R_i\mid Y_i}$ on both parts. For $p$ keep that rule on the common part and output a constant vector on the remainder. This gives a rule from $Y_i$ under $p$ with error at most $d_i+\epsilon_i$. Under either law conditioning the mutual information also on the part indicator changes it by at most $h(\epsilon_i)$ by the chain rule. With this conditioning the common contribution agrees and the remainder contributes zero for the new rule. Apply (3) to that rule to get (6).

For $s\le1/2$, averaging (6) in (5) now gives

$$
 \frac{\ln K}{nL_J}\ge
      \psi(d+s)-\eta_n-\frac{\kappa+2h(s)}{L_J}
$$

by convexity and monotonicity of $\psi$ and concavity of $h$. Uniform continuity of $\psi$ and $L_J\ge1$ give a $c_\delta>0$ such that $\kappa<c_\delta$ contradicts (1) for all sufficiently large $n$. This proves the theorem.

## Consequences and limits

For exact prediction, conditional on a list of labels, take the $K$ most likely matrices. With $K$ as in (1), their conditional mass is at most $\exp(-c_\delta n/2)$ except on label lists of probability at most $\exp(-c_\delta n/2)$ by Markov's inequality. In particular typical label lists admit more than $K$ distinct matrices. The same applies to the best $K$ centers for covering by balls of error at most $d$.

For example, suppose that among players with label $v$ the possible vectors of games against $J$ lie in a binary affine space of dimension $r_{v,J}$. The spaces may vary with both the label and the group. For every fixed $0<\epsilon<1$,

$$
      P\left(\sum_{i=1}^n r_{V_i,J}\le(1-\epsilon)n L_J\right)
                \le \exp(-c_{\epsilon\ln2} n)
$$

for all large $n$. On any such profile of labels we can include every possible matrix in a list of size at most $\lfloor 2^{(1-\epsilon)n L_J}\rfloor$, and apply (1) with zero error. Outside those profiles we can leave the list empty. This tests the ranks in a proposed construction without requiring any independence of the games within a vector.

If $M=o(n^2 2^n)$, take $\alpha\to0$ slowly enough that $\alpha n^2 2^n/M\to\infty$. Discard from $C$ the players with $p_x<\alpha/M$, of total mass at most $\alpha$. Every remaining nonempty group satisfies

$$
       nL_J\ge n^2p(J)\ge\frac{\alpha n^2 2^n}{M}\,|J|2^{-n}.
$$

Thus even with the labels given, lists of size $\exp(O(|J|2^{-n}))$ cannot reproduce the games against such a group with appreciable probability at any fixed error below $1/2$. The sampling law may be nonuniform and the error uses its weights. Finding one common predecessor need not require reproducing the games against a whole group. The result gives no lower bound of order $n^2 2^n$ for unrestricted tournaments.

## Finite checks

Run `python3 coding.py` for the [program](coding.py) with [recorded output](coding.txt). It enumerates the invariant experiment for $n=2$ on the Paley tournament of order seven with uniform $p$. For each of three label maps and each of the 127 nonempty groups it checks (2) and tests (4) for the full vector of outcomes and its parity. For each label pair the program finds two matrices covering as many ordered pairs as possible, first with exact prediction and then with one allowed bit error. Every useful center in the second search differs from an observed matrix in at most one bit, so the search includes even centers that no pair realizes. The coverage counts use integers. The checks of (5), the transfer in (6) before invoking (3), and the other information calculations use floating point with tolerance $10^{-10}$. These finite checks are independent of the limiting argument.

OpenAI Codex (GPT-6) developed and drafted this argument under the submitter's direction.
