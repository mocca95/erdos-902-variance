# Testing skew lifts of universal sets from binary fields

Tony Montero Canete · 27 December 2026 · Research notes for Erdős problem 902

Let $F=\mathbb F_{2^d}$ and $H=F^*$. A useful one-sided construction is the hyperplane
$U=\{z\in H:\ell(z)=0\}$ for a nonzero binary linear form $\ell$ on $F$. For every set $Y\subseteq H$ of size at most $d-1$, some translate $xY$ lies in $U$. Indeed the equations $\ell(xy)=0$ for $y\in Y$ have a nonzero common solution. This is the binary case of the [Singer construction for universal sets](https://arxiv.org/abs/0711.1604). A Cayley tournament requires that the connection set contain exactly one of each pair of nonidentity inverse elements. Imposing this condition by pairing different fibers of a larger group leaves a short obstruction even for nonlinear variants of the hyperplane.

Let $K$ be a group of odd order $m>1$ acting by field automorphisms $\sigma_i$ of $F$. Write
$$
 G=H\rtimes K,\qquad (x,i)(y,j)=(x\sigma_i(y),ij).
$$
Use any skew connection set $D$ with $1_G\notin D$, writing $D_t=\{z\in H:(z,t)\in D\}$. A player $g$ beats $h$ if $g^{-1}h\in D$. When $|G|\ge n$ this makes $S_n$ equivalent to $D$ containing a left translate of every $n$-subset of $G$.

For $0\le r<d$, call $t\ne 1_K$ admissible if the indicator of $D_t$ on $H$ extends to a binary polynomial function of degree at most $r$ on $F$ with value one at zero. Degree means total degree in the $d$ binary coordinates, after multilinear reduction. Let $a_r$ count such $t$.

**Proposition.** If $a_r>0$, there is a set with no common predecessor of size at most
$$
 (2^{r+1}-1)\left(\left\lfloor\frac{m\ln m}{a_r}\right\rfloor+1\right).
$$
No assumption on the other fibers is required beyond skewness.

**Proof.** Fix an $(r+1)$-dimensional binary space $W\subseteq F$. In team $i$ (the elements with second coordinate $i$) select the $2^{r+1}-1$ players whose first coordinates are $x^{-1}$ for $x\in W\setminus\{0\}$. A player $(y,j)$ from team $j=it$ loses against a selected player precisely when
$$
 \sigma_{i^{-1}}(xy)\in D_t.
$$
For an admissible $t$, this indicator is the restriction to nonzero $x\in W$ of a polynomial of degree at most $r$ equal to one at zero. The variable transformation is binary linear. The sum of the values on all of $W$ is zero modulo two, since each monomial misses at least one variable. Thus at least one nonzero $x$ gives a win for its selected player. No member of team $j$ can be a common predecessor of the selected players.

Draw $s=\lfloor m\ln(m)/a_r\rfloor+1$ team indices independently uniformly. A fixed $j$ has probability $(1-a_r/m)^s<1/m$ of escaping the previous test at all selected teams. Some choice leaves no escaping team, proving the bound.

For $|G|\ge n$ with $S_n$ and $2^{r+1}-1<n$ this gives
$$
 \frac{a_r}{m}<\frac{(2^{r+1}-1)\ln m}{n-(2^{r+1}-1)}
$$
whenever $a_r>0$. In particular, if $\ln m=o(n)$ and $r$ is fixed, only a vanishing fraction of the fibers can take this form. Assigning a linear hyperplane to one member of each inverse pair of nonidentity indices and the required complementary inverse to the other therefore fails. The same obstruction applies to every fixed degree even if the extension has value zero at zero. In that case select $(x,i)$ instead, and test team $j=it^{-1}$. By skewness the indicator of a win of $(x,i)$ against $(y,j)$ is
$$
 1+\mathbf1_{D_t}\big(\sigma_{j^{-1}}(xy^{-1})\big)
$$
over the binary field. This polynomial has value one at zero. The same counting bound applies separately to indices of this second kind. This leaves unrestricted skew universal sets open, in particular the case $m=1$.

OpenAI Codex (GPT-6) developed and drafted this note under the submitter's direction.
