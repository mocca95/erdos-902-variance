# A negative moment in the original star laws

Tony Montero Canete · 28 December 2026 · [Erdős problem 902](https://erdosproblemaday.com/problem/902)

The [overlap construction](coherent.md) and its [full degree version](fullstars.md) give consistent laws on up to $n$ stars in a tournament of order $O(n2^n)$. A star records all games of one player. We prove that **neither of those particular families extends to a joint law**, without the [perturbation](nonextension.md). The obstruction is conditional on a specific positive-probability observation of $n-r$ stars, with $r$ a large even constant. This leaves open the order of the least tournament in which every $n$ players have a common predecessor.

Use the notation of the overlap construction throughout. More generally use $k_i=t_i+K$ for any fixed integer $K\ge2$ in its formula (3), including $K=2,1000$. Take the constant $C$ sufficiently large depending on $K$, then take $n$ sufficiently large. All rates below use natural logarithms. We use $q=2^{-1/4}$, $a_t=(1-q^{t+1})/(1-q)$, $b_t=\lfloor Cn2^t a_t\rfloor$ and $M=b_n$. The fair law has one independent fair bit per game. Write $d_U$ for the number of players beating all of $U$. A failure is $d_U<b_t$ at depth $t=n-|U|$. Validity means absence of failures among all subsets of the observed set. Write $f_T$ for the local density on the stars of $T$, relative to the fair law.

## The setting

Choose a large constant integer $D$, as specified below. Take an even constant $r>\max(D,20C)$ sufficiently large depending also on $D$. Fix $p=n-r$ stars $P$ as follows.

* Choose a set $B$ of $m=b_r$ outside players beating all of $P$.
* Divide $L=V\setminus(P\cup B)$ as equally as possible into $p$ classes $L_i$, $i\in P$. Each player of $L_i$ loses to $i$ and beats every other member of $P$. The games within $P$ are arbitrary.

This observation is valid. For $s$ fixed stars queried together with $1\le s<p$ there are at least $m+(p-s)\lfloor |L|/p\rfloor$ outside predecessors. For $s\le p/3$ this exceeds $M/2$, and for $p/3<s<p$ even one class suffices since $b_{n-s}\le 7Cn2^{n-p/3}$. The case $s=p$ holds by construction. Thus $f_P>0$ here.

For any $Y\subset L$ of size $r$ put $S=P\cup Y$. Use $\mathbb E_*$ and $\|\cdot\|_1$ for expectation and absolute first moment for fair games conditional on the fixed data on $P$. The full failure
$$
 J=\{d_S<b_0\}
$$
has probability $\rho=\Pr(\operatorname{Bin}(m,2^{-r})< b_0)$, since only $B$ can supply a predecessor. In particular
$$
 e^{-3.5 Cn}<\rho<e^{-3.4 Cn}.                                           \tag{1}
$$
Indeed, for fixed $r$ the rate $-\ln\rho/(Cn)$ tends by the binomial mass formula and Stirling's formula to
$$
 -\ln a_r+(2^r a_r-1)\ln\frac{1-1/(2^r a_r)}{1-2^{-r}},
$$
which tends as $r\to\infty$ to $a_\infty-1-\ln a_\infty=3.4470\ldots$.

The following approximation is our main step. Let $P_z^S$ be the averaging operator from the overlap construction on $S$, extending the vector $z$ by zeros on $P$. For every player outside $S$ independently it refreshes the game against at most one $i\in Y$ with a fresh fair bit, choosing $i$ with probability $z_i$. Use the signed measure of that construction with constant orders $K$ on $Y$. We will prove, uniformly in $Y$,
$$
 \left\|f_S-1+\int P_z^S 1_J\,dK_{Y,(K,\ldots,K)}(z)\right\|_1=o(\rho).      \tag{2}
$$
In particular this is a relative error estimate on the scale of a rare event. The uniform error bound on valid configurations in the construction alone would be insufficient.

## Estimates for one change

Here and below the choices of constants can be made in the order $K$, small $\epsilon,\delta$ from the overlap proof, large $C$, large $D$, large $r$, large $n$. We give the estimates also on every nonempty $T\subseteq S$. Let $G_T$ denote validity on $T$ or multiplication by its indicator. Set
$$
 \theta_t=\epsilon 2^{-t/2},\qquad A_t=\delta\epsilon Cn2^{t/8},\qquad
 W_U=A_t+\theta_t(b_t-d_U).
$$
Write $W_T^*$ for the largest $W_U$ over failing $U\subseteq T$, or zero if none. Put $\|h\|_{*,T}=\sup e^{-W_T^*}|h|$ on all observations of $T$. Distinguish this weighted supremum norm from the conditional first moment above.

Start with the conditional fair data, then apply at most one of the changes $P_z^T$ of the construction, with arbitrary fixed allowed $z$ including zero. We record estimates for the resulting configuration before any multiplication by coefficients.

**Deep failures.** For a nonempty $U\subseteq T$ of depth $t$ write $l=|U\cap Y|$. When $l>0$, $d_U$ dominates the count obtained using only players outside $S$. This count is a sum of independent indicators. Writing $H=U\cap P$, $Z=\sum_{i\in H}z_i$, its mean is at least
$$
 2^{-l}\left[(1-Z)(b_{t+l}-n)+
       \tfrac12\sum_{i\in H}z_i(b_{t+l+1}-n)\right]
 \ \ge\ b_t+0.6 Cn2^{3t/4}.                                              \tag{3}
$$
The sum is absent for empty $H$. This uses validity on $P$ and $b_{u+1}/2-b_u\ge0.8 Cn2^{3u/4}$. The bits to the $l$ new players stay fair even conditional on the refresh choices. For $l=0$ an untouched $U$ is valid. For a touched $U\subseteq P$, using the original count including players inside $T$, the mean is at least
$$
 (1-Z)b_t+\tfrac12 Z b_{t+1}-nZ\ \ge\ b_t+0.7 Z Cn2^{3t/4}.
$$
The subtraction covers candidates inside $T$ whose games stay unchanged. By the support estimate (2) in the overlap proof, $Z\ge 1/(16(t+1)^2)$ in this case. Here the count itself is a sum of independent indicators and constants with the fixed games on $P$.

Consequently, for some absolute $c>0$ and all $U$,
$$
 \mathbb E[1_{\{U\text{ fails}\}}e^{2W_U}]
 \le \exp(-c Cn2^{t/8}).                                                  \tag{4}
$$
Indeed a lower comparison of mean $b_t+g$ as above gives log bound $2A_t+2\theta_t^2 b_t-\theta_t g$ using $1-e^{-2\theta_t}\ge 2\theta_t-2\theta_t^2\ge\theta_t$. Take $\epsilon,\delta$ small using $\inf_{t\ge0}2^{t/8}/(t+1)^2>0$. The empty set never fails. Thus $\mathbb E e^{2W_T^*}\le2$ by summation, and by choosing $D$ large we may bound the sum of (4) for $t\ge D$ by $e^{-20Cn}$.

**Shallow failures.** If $P\nsubseteq T$ or the change has a positive coordinate at some $i\in P\cap T$, the probability of *any* failure with $t<D$ is at most $\exp(-\exp(\Omega(n)))$. In fact, if $U$ omits a member $j$ of $P$, the class $L_j$ outside $S$ supplies independent chances of at least $(1-1/4)2^{-r}$. If $P\subseteq U$, players of $L_i$ outside $S$ supply chances at least $z_i 2^{-r-1}$. On an active face $z_i\ge1/(16n^2)$ by the support estimate applied to $\{i\}$. In both cases the mean grows exponentially and the threshold is $O_D(Cn)$. This also proves the same small probability for shallow failures omitting a member of $P$ with no change.

When $P\subseteq T$ a change only on players of $Y\cap T$ preserves the conditional fair law, since every refreshed bit is outside the fixed data. If $P\nsubseteq T$, a game to a member of $P\setminus T$ may be refreshed and we do not use invariance. For $1\le t<D$ and $U$ containing all of $P$, $d_U$ has binomial law with $m$ trials and probability $2^{t-r}$. The following bound holds for large enough fixed $r$,
$$
 \mathbb E_*[1_{\{U\text{ fails}\}}e^{W_U}]\le e^{-4.2 Cn}.
$$
To check it, use $\lambda=\ln(a_r/a_t)\ge\theta_t$ in place of $\theta_t$ on the failure, increasing the integrand, and apply the exponential moment bound. The log bound divided by $Cn$ is at most
$$
 \delta\epsilon 2^{t/8}-2^t(a_r-a_t-a_t\ln(a_r/a_t))+o(1).
$$
For each of the finitely many $t$ one may first examine this expression with $a_r$ replaced by $a_\infty$. At $t=1$ the subtracted term is $4.3675\ldots$. For $t\ge2$ it is at least $2^t a_\infty q^{2t+2}/2>2.21\cdot 2^{t/2}$ by $x+(1-x)\ln(1-x)\ge x^2/2$. These bounds allow small fixed $\epsilon,\delta$ independently of $D$. Also $\ln(a_\infty/a_t)\ge q^{t+1}$ suffices for the comparison with $\theta_t$.

Combining these estimates and (4), for the original conditional data and every proper $T\subset S$,
$$
 \mathbb E_*[1_{G_T^c} e^{W_T^*-A_0}]\le e^{-4.1 Cn}.                      \tag{5}
$$
This bound also holds for the sum of the corresponding individual failure terms over all proper $U\subset S$, replacing $W_T^*$ by $W_U$ in each term. For shallow failures missing a fixed star one may use Cauchy–Schwarz with (4). For $T=S$ the bound in (5) becomes $O(\rho)$, since on $J$ the full-set term is $e^{\epsilon(b_0-d_S)}$. Consecutive binomial masses going down from $b_0-1$ have ratio at most $1/4$ for large $r,n$, by the mass formula. This bounds the weighted tail by a constant times $\rho$.

## Summing the corrections

Let $h_T=\sum_{U\subsetneq T}(-1)^{|T|-|U|+1}f_U$ and $\Delta_T=f_T-h_T$ for nonempty $T$. Then
$$
 f_T=1+\sum_{\varnothing\ne U\subseteq T}\Delta_U,\qquad
 h_T=1+\sum_{\varnothing\ne U\subsetneq T}\Delta_U                           \tag{6}
$$
by inversion. In particular it suffices to add the errors over subsets once. We have $\|h_T\|_\infty\le 2^{n+1}$.

Use $E_T=\mathcal R_T-G_T$ from the overlap iteration. Its terms are the negatives of the nonempty face integrals, applying $P_z^T$ to the product of the input and the grouped coefficient at the changed data. Recall these consequences of the construction.

* $E_TG_T=0$. Each grouped coefficient on face $F$ has absolute value $\le2^{|F|}$ and can be nonzero only at a failure of depth $v=\max_{i\in F}t_i$, where the $t_i$ are its retained indices.
* $\|E_T\|_{*,T}\le e^{-5000n}$ in operator norm. The sum of terms with $v\ge D$ has norm at most $e^{-20Cn}$ upon increasing $D$. Indeed (5) of the overlap proof, including its counting and variation bounds, gives at each $v$ a bound $\exp[O(n(v+K)^2)-c' Cn2^{v/32}]$ for some $c'>0$.
* For $v<D$ the sum of absolute masses including coefficient bounds is at most $\exp(O_{D,K}(n))$. Restricting to faces contained in $Y$ reduces this to $n^{O_{D,K,r}(1)}$. There are at most $(D+1)^r$ such face and index choices. In the variation estimate before taking the exponential upper bound in the overlap proof, the derivative order sum is at most $r(D+K)$ on such faces, giving the polynomial bound.

Iteration of $\mathcal R_T=G_T+E_T$, using $E_TG_T=0$, gives
$$
 \Delta_T=-1_{G_T^c} h_T+ G_T E_T(h_T+u_T),\qquad
 u_T=1_{G_T^c}\sum_{j\ge1}E_T^j h_T .
$$
Since $W_T^*\ge A_0$ on invalid data, the norm of $1_{G_T^c}h_T$ is at most $2^{n+1}e^{-A_0}$. Hence
$$
 |u_T|\le e^{-4900n} e^{W_T^*-A_0}1_{G_T^c}.                              \tag{7}
$$
We can omit the factor $G_T$ before $E_T$ at a cost in conditional first moment of at most $e^{-4900n}\mathbb E_*[1_{G_T^c}e^{W_T^*-A_0}]$, by the same norm estimate applied to $E_T(h_T+u_T)$.

Terms of $E_T(h_T+u_T)$ with $v\ge D$ have total first moment at most $e^{-19Cn}$ by the norm bound and $\mathbb E_*e^{2W_T^*}\le2$. For the shallow terms where $P\nsubseteq T$ or an active coordinate lies in $P$, a shallow failure at the changed data is required. By the doubly exponential bound, Cauchy–Schwarz, (4) summed over subsets, and (7), the total first moment here is at most $e^{-19Cn}$ as well. In applying these estimates we fix the change parameters before taking absolute expectations and then integrate against total variation.

There remain only shallow terms on faces of $Y$ with $P\subseteq T$. Each change on such a face preserves the conditional fair law. Thus for proper $T\subset S$ the atom term $-1_{G_T^c}h_T$ and all remaining integrals together have first moment at most
$$
 (1+n^{O_{D,K,r}(1)})(2^{n+1}+1)e^{-4.1 Cn}
$$
by (5) and (7). It follows from (6), counting at most $2^n$ terms, that $\|h_S-1\|_1\le e^{-3.9 Cn}$.

For $T=S$, (7) and the $O(\rho)$ version of (5) allow us to drop $u_S$ in the remaining integrals at cost $o(\rho)$ even after the polynomial factor. We may replace $h_S$ by one in them and in the atom term by the last first moment estimate. All configurations with any proper failure at the point where the coefficient is evaluated can then be discarded by (5), again at cost $o(\rho)$. With no proper failure the only contributing family is the singleton full failure, on $J$, with sign $+1$ and every index $t_i=0$. Reinstating $1_J$ also on configurations with a proper failure has the same negligible cost. By the face restriction property, the atom and all these faces in $Y$ together give precisely the signed measure on $Y$ with orders $K$. With the minus sign in $\Delta_S$ and (6) this proves (2).

## The sign

Choose $H\subseteq B$ of size $h=Kr$ and let $Z_y$ be the product of the $h$ signs of the games from $H$ to $y\in L$, positive signs denoting wins by the player of $H$. Put $\chi=\prod_{y\in Y} Z_y$. Since $h,r$ are fixed and $m$ grows, this is possible for all sufficiently large $n$.

Conditional on $d_S=j$ under the fair law with $P$ fixed, the $j$ successful rows of $B$ are a uniform subset. Their row products over $Y$ equal one, and on every other row the product has conditional mean $-2^{-r}/(1-2^{-r})$, independently given the successful subset. Given $J$, $d_S/m$ tends in probability to $2^{-r}/a_r$ by the geometric ratio bound. Sampling $h$ rows without replacement differs from independent sampling by probability $O(h^2/m)$ under the usual coupling. Consequently
$$
 \frac{\mathbb E_*[\chi 1_J]}{\rho}
 \ \longrightarrow\
 \left(\frac{2^{-r}/a_r-2^{-r}}{1-2^{-r}}\right)^h>0                       \tag{8}
$$
since $h$ is even.

The changes supported in $Y$ are self-adjoint under the conditional fair law, being mixtures of averages over subsets of independent bits. On $\chi$ the eigenvalue is $(1-\sum_{i\in Y}z_i)^h$. By integration by parts in the signed measure formula its integral equals
$$
 h!\int_{z_i\ge0}\phi(z)\prod_{i\in Y}\frac{z_i^{K-1}}{(K-1)!}\,dz .
$$
Here $h=Kr$, so all derivatives together leave a constant and the two derivative signs cancel. This positive quantity is bounded below independently of $n$, since $\phi=1$ throughout $[0,1/(64r)]^r$ for sufficiently large $n$ by the defining inequalities. Equations (2) and (8) and $\mathbb E_*\chi=0$ now give
$$
 \mathbb E_{f_S}[\chi\mid P]=\mathbb E_*[\chi f_S]/f_P\le -c_r\rho            \tag{9}
$$
for some $c_r>0$, uniformly in $Y$. The conditioning denotes the prescribed star data, and $f_P$ is between $1/2$ and $2$.

## Removing collisions

For any deterministic $N$ signs $z_y$, and fixed even $r$, the average of their product on distinct ordered $r$-tuples is at least $-O_r(N^{-r/2})$ for large $N$. To see this, write $s=\sum z_y$ and apply inclusion-exclusion on equalities between positions in the unrestricted sum. The leading term is $s^r$. Each other term is up to sign $N^a s^b$ for a partition with $a$ blocks of even size and $b$ of odd size, with $2a+b\le r$ and $b\le r-2$. If $|s|/\sqrt N$ is sufficiently large in terms of $r$, the leading term dominates all other terms together. Otherwise each term is $O_r(N^{r/2})$. Divide by the falling factorial $(N)_r$.

A joint law extending the original laws would allow this deterministic bound conditional on the fixed data with $N=|L|$ and signs $Z_y$. But $N^{-r/2}=o(\rho)$ by $r>20C$, $\ln N\sim n\ln 2$ and (1), contradicting (9). In particular even the full degree positivity result with at most $n/4$ fixed stars leaves room for this obstruction after a much longer prefix.

Run `make original` for [exact tests](original.py) of the row products, the change multiplier and the distinct tuple calculation in small examples. Their [output](original.txt) is independent of the asymptotic proof.

OpenAI Codex (GPT-6) developed and drafted this argument under the submitter's direction.
