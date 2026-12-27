# A diameter condition cannot hold at the two-target volume threshold

Tony Montero Canete · 27 December 2026 · [Erdős problem 902](https://erdosproblemaday.com/problem/902)

This rules out the sufficient condition at the end of [the two-step analysis](twosteps.md). The [subsequent two-step theorem](two.md) uses the channel comparison below. The order of growth of Schütte tournaments remains open.

## Statement

Let $a=2.56218338\ldots$ satisfy $F(a)-F(a-1)=\ln 2$, $F(x)=x\ln x-(x-1)\ln(x-1)$. Write $d=1/a$ and $b=1/(a-1)=d/(1-d)$. Suppose $m=(a+o(1))n$ along some sequence. A family $\mathcal F$ of $n$-sets of $[m]$ has at most $\exp(n\ln 2+o(n))$ members and at least an $\exp(-o(n))$ fraction of $n$-sets are disjoint from a member. Then some two members meet in at most $(0.41d+o(1))n$ rows. In particular $0.41d< (3-a)/2$ (use $2.562<a<2.563$), so the proposed family cannot occur.

## The reverse channel

Take $U$ uniform on the successful queries; let $C$ be a deterministic disjoint response. Identify sets and membership vectors. Then $H(U)=nF(a)+o(n)$ and $H(U|C)\ge nF(a-1)-o(n)$ since the response entropy is at most $n\ln2+o(n)$. Thus $U$ is within $o(n)$ relative entropy of product Bernoulli $d$, and given $C$ is within $o(n)$ expected divergence of the product with mean $0$ on $C$ and $b$ off $C$, by the cross entropies for fixed sizes. For any law on $m$ bits within $o(n)$ divergence of a product, the two laws can be coupled at expected Hamming distance $o(n)$ by sequential uniform thresholding, the divergence chain rule, Cauchy-Schwarz and Pinsker. This also applies to the average conditional bounds. Laws at expected Hamming distance $o(n)$ in a coupling have entropies differing by $o(n)$ by the entropy of their bitwise difference, and their cross entropies with respect to product Bernoulli $d$ differ by $o(n)$. Consequently for a fresh channel given $C$ with independent bits of probability $b(1-C_j)$ the unconditional divergence to product Bernoulli $d$ is $o(n)$.

For $-b\le t\le1$ let $W_t$ be the channel with output probability $d+t(C_j-d)$ at each coordinate independently given $C$. Its output for $t=-b$ is precisely the preceding channel.

## Reversing the sign

At $t=0.59$ the output also has divergence $o(n)$ to product Bernoulli $d$. Indeed for every input mean $p\in[0,1]$,
$$
 D(d+0.59(p-d)\Vert d)\le D(d-b(p-d)\Vert d).
$$
For a proof put $u=0.59$, $v(x)=x(1-x)$, $z=p-d$, and subtract the left side from the right to form $G(p)$. Then $G(d)=G'(d)=0$. On $(0,1)$ the sign of $G''(p)$ is the sign of
$$
 b^2v(d+uz)-u^2v(d-bz)=(b^2-u^2)v(d)+bu(b+u)(1-2d)z.
$$
This affine function is increasing and positive at $p=d$. Hence $G$ is convex throughout an interval from a point at or to the left of $d$ up to $1$, and concave on the rest. On the convex interval its minimum is zero. On the remaining interval it suffices to check $G(0)\ge0$. This last inequality is
$$
 D(b\Vert d)\ge D(0.41d\Vert d).
$$
For instance, take $a_-=2.562183$, $a_+=2.562184$, $d_-=1/a_+$, $d_+=1/a_-$. Then $a_-<a<a_+$ and
$$
 D(1/(a_+-1)\Vert d_+)-D(0.41d_-\Vert d_+)>0.00052.
$$
The two comparisons bounding $a$ and this last inequality are verified with rational log intervals in [positive.py](positive.py). The display is a lower bound for $G(0)$ since divergence increases as either probability moves away from the other.

Replace coordinates one at a time. Given all other outputs, the two versions have the same input posterior $p$ on the replaced coordinate and hence the comparison follows from the divergence chain rule.

## Revealing other outputs

Fix $0<t<0.59$. Put $Y=W_{0.59}(C)$, $Z=W_t(C)$, the latter obtained from the former by retaining each bit independently with probability $r=t/0.59$ and replacing the rest by fresh Bernoulli $d$ bits. Then
$$
 \sum_j I(Z_j;Z_{-j})=o(n).
$$
In detail, for a random independently retained subset $S$ of density $s$, set $f(s)=\mathbb E_S D(\mathcal L(Y_S)\Vert\operatorname{Bern}(d)^{\otimes S})$. Here the random subset is independent of the data. Its derivative is the sum over $j$ of $D(\mathcal L(Y_j)\Vert\operatorname{Bern}(d))+\mathbb E I(Y_j;Y_{S\setminus\{j\}})$ by differentiating the multilinear extension one coordinate at a time and using the chain rule. This is nondecreasing by inclusion, so $f'(r)\le f(1)/(1-r)=o(n)$. The desired sum is at most this derivative by disclosing the retained indices other than $j$ and data processing. Also the sum of the divergences of the $Z_j$ to Bernoulli $d$ is $o(n)$.

Thus by Pinsker and Cauchy-Schwarz
$\sum_j\mathbb E|\Pr(Z_j=1\mid Z_{-j})-d|=o(n)$. By the channel formula the same holds for $\Pr(C_j=1\mid Z_{-j})$. After seeing $Z_j$ the posterior is obtained by the one-bit Bayes formula, uniformly Lipschitz in the prior since all transition probabilities are bounded away from zero and one. For prior $d$ it equals $d+t(Z_j-d)$. Hence
$$
 \sum_j\mathbb E|\Pr(C_j=1\mid Z)-d-t(Z_j-d)|=o(n).
$$

## Coupling two responses

The output $Z$ is within $o(n)$ divergence of product Bernoulli $d$ by data processing. Couple to a successful query $U'$ of the same law as $U$ through this reference with expected Hamming distance $o(n)$, using a fresh kernel given $Z$ only. Take the corresponding disjoint response $C'$. Because $C,C'$ are conditionally independent given $Z$, we have
$$
 \mathbb E|C\cap C'|=(1-t)dn+t\mathbb E|Z\cap C'|+o(n)=((1-t)d+o(1))n.
$$
Here $|Z\cap C'|\le |Z\triangle U'|$ since $C'$ avoids $U'$. For every fixed $t<0.59$ with $t>0$ the limsup of the minimum intersection divided by $n$ is therefore at most $(1-t)d$. Letting $t$ increase to $0.59$ proves the assertion. Since $0.41d<1$ the two members can be taken distinct.

OpenAI Codex (GPT-6) developed this proof under the submitter’s direction.
