# A limiting upper bound and the role of binary hyperplanes

Tony Montero Canete · 29 December 2026 · [Erdős problem 902](https://erdosproblemaday.com/problem/902)

For a tournament of order at least $n$, write $S_n$ for the property that every $n$ players have a common predecessor. Let $f(n)$ be the minimum possible order. Put
$$
 \alpha_*=\frac{5-\sqrt{13}}{2},\qquad a_*=\log_2(2\alpha_*).
$$
We prove
$$
 \boxed{\limsup_{n\to\infty}\frac{f(n)}{n^2 2^n}
                   \le (1-a_*^2)\ln 2=.5336490351\ldots .}               \tag{1}
$$
In particular $f(n)\le .53365\,n^2 2^n$ for all sufficiently large $n$. The order of growth remains open.

The proof takes limits in the [binary construction with three groups](three.md). We then prove a converse concerning the **dimension** of that random construction, even when the internal games of the main teams can be chosen adaptively. For the family specified below, any fixed dimension ratio $a>a_*$ leads to failure with probability tending to one. This includes changing the two-bit law together with the probability that a hyperplane reserve wins outside its hyperplane. This restriction on the dimension gives no universal lower bound on $f(n)$, nor does it establish sharpness of the union bound on orbits.

## Taking the limit

Keep all rules of the binary construction. Choose
$$
         \tfrac12<\alpha<\alpha_*,\qquad 0<a<L:=\log_2(2\alpha)<a_*,
              \qquad C>(1-a^2)\ln 2 .
$$
Here $a_*<1/2$, so the number $B$ of tags per team in that construction still grows exponentially. The mean logarithmic gain against a hyperplane reserve is strictly positive, since
$$
              4(1-\alpha)(1-\alpha/4)>1
$$
with equality at $\alpha_*$. Keep $\kappa=-\log_2(.98)<.03$. In the proof of [the binary bound](three.md) use the same cutoff $\delta n$ for the number $h$ of reserves and the number $g$ of guards, and the cutoff $\delta n+\kappa g$ for the number $e$ of repeated entries beyond the first in each main tag. Choose a fixed $\delta>0$ small enough that
$$
                a-L(1-\delta)+(1+L)\delta+.58\delta<0 .
$$
Choose $p_0,p$ strictly below and sufficiently close to $1/2$ that $-\log_2(2p_0)<\delta$, $\ln(2p)+\delta\ln(1.02)>0$ and $J=-\log_2(1-p)>.99$.

The guard and repetition tests eliminate lists with $h\ge\delta n$ or $e>\delta n+\kappa g$ in the union bound. The analogue of (7) of the binary proof for the other lists passing (4) is
$$
   4^eK\le n^4 2^{[a-L(1-\delta)+(1+L)\delta]n+.58g},
$$
since $L+\kappa+(1+L)\kappa<.58$. This decays exponentially for $g\le\delta n$. For $g>\delta n$ we still have $J>.58$, so the bound on $T_U$ remains subexponential. The remaining proof uses only positivity of the logarithmic gains, the same binary table, and the strict comparison of $C$ with $(1-a^2)\ln2$. It gives $\limsup f(n)/(n^2 2^n)\le C$. Taking first this limit superior for fixed parameters, then letting $C$ decrease to the indicated threshold and $a,L$ approach $a_*$ from below gives (1).

## The family for the converse

Use $d=\lfloor an\rfloor$ with $0<a<1$, $V=\mathbb F_2^d$ and $H=2^d$. Give each of $m$ teams the same positive number of full tags, with vectors $v_i\in V$ fixed before the games are sampled. Each tag has $H$ players, as in the binary construction. Require $m\ge n^{10}$, total order $O(n^2 2^n)$, and
$$
 \left|\mathbb E_i(-1)^{v_i^Tz}\right|\le n^{-4}
                       \quad (z\ne0) .                                 \tag{2}
$$
Here the mean is uniform over teams. This includes the full set of team vectors $v_i=i$ of the preceding proof. It also permits much fewer teams, for example $m=n^{10}$ uniform independent vectors satisfy (2) with high probability by Hoeffding's inequality. For each fixed $a<1$, such polynomially many teams with at least one full tag per team fit within the allowed order for large $n$.

Retain the rules of the binary construction, using $v_j^Tx-v_i^Ty$ in the table for tags on teams $i<j$. Use fixed parameters
$$
             0<\rho<1,\quad 1/2<\alpha<1,\quad 0<p,p_0<1/2 .
$$
Choose the table probabilities of $00,01,10,11$ as
$$
             \rho/2,\quad(1-\rho)/2,\quad(1-\rho)/2,\quad\rho/2.
$$
The hyperplane reserves win against an entire main tag with probability $\alpha$ if its team vector is perpendicular to their type and $\alpha\rho$ otherwise. Thus the attenuation outside the hyperplane equals the conditional probability of beating the other table index given a win at one index. Keep the three group sizes, the guard advantage $.51$ against reserves, the fair games among reserves and among guards, and the independence assumptions of the binary proof. The guard maps to the same range as before may be arbitrary and are fixed before sampling the games. We allow all games inside main teams to be decided after the random choices.

**Dimension bound.** If the probability of $S_n$ does not tend to zero, then
$$
                  a\le\log_2(2\alpha),\qquad \alpha\le\alpha_*.          \tag{3}
$$

Moreover, equality $\alpha=\alpha_*$ under this probability hypothesis requires $\rho=1/4$. Thus $a=a_*$ requires both $\alpha=\alpha_*$ and $\rho=1/4$.

## Short tests inside the list

To prove failure we exhibit lists of $n$ targets with probability $o(1)$ of having a common predecessor. The lists may use randomness independent of all games. The event $S_n$ requires success on each such list. We allow every main candidate to ignore all tests in its own team, so the existence of even one choice of internal games satisfying $S_n$ implies success in this relaxed test.

Write
$$
       A=2(1-\alpha),\quad B'=2(1-\alpha\rho),\quad b=\alpha(1+\rho),
              \qquad (A+B')/2=2-b.
$$
First consider lists with $h$ hyperplane reserves, $g$ guards and $s$ main tags. Each main tag has one or two distinct targets, with $e$ double tags, so $n=s+e+h+g$. Take their teams independently and uniformly at random. With probability $1-o(1)$ these teams are distinct. We bound the probability of success **and** distinct teams, treating the other outcomes as an error. For any proposed target team choose, say, its first tag. In a double tag use vectors $0,z$ for some prescribed nonzero $z$. In a single tag use vector $0$.

For an unoccupied team $i$ the success probability of any main candidate, divided by $2^{-n}$, is
$$
       [2(1-p)]^g
       \prod_{\text{double tags with difference }z}
                       2\rho^{\mathbf1_{\{v_i^Tz\ne0\}}}
       \prod_{\text{listed reserves of type }z}
            A^{\mathbf1_{\{v_i^Tz=0\}}}(B')^{\mathbf1_{\{v_i^Tz\ne0\}}}.      \tag{4}
$$
Indeed, a double tag requires either one win or both table outcomes. For an occupied team, ignoring its own tag increases this bound by a factor at most $2/\rho$. Each outside guard has success probability at most $2^{-n}$ times
$$
               2^e(2p)^s(1.02)^h .
$$
A guard must win at least one game against each tag. The corresponding factor for an outside reserve for repetitions is $2^e(2p_0)^s(.98)^g$. For a fixed outside hyperplane reserve the expected success probability on the distinct-teams event is at most $2^{-n}$ times
$$
              2^e\big(b+O(n^{-4})\big)^s(.98)^g .                      \tag{5}
$$
For the last bound, on distinct teams the formula before averaging has one factor $2\alpha$ or $2\alpha\rho$ per tag. Drop the distinctness indicator on this nonnegative product and average it under independent team choices using (2). Candidates on the list can always be omitted. Since the tournament has $O(n^2 2^n)$ players, making each of these ratios $o(n^{-2})$ suffices.

To control (4), fix a subspace $S\subset V$ of size $N=2^{\lfloor(\log_2 n)/2\rfloor}$. For nonzero $z$ in $S$, repeat the difference $z$ equally often in the double tags, and use each such $z$ as the type of equally many distinct listed reserves. The required multiplicities are available since $a<1$. For any team $i$, either all these evaluations vanish, or exactly $N/2$ of the $N-1$ nonzero vectors give a one. This controls (4) uniformly, including teams with $v_i=0$.

## Necessary conditions from the tests

**First, $b<1$.** Suppose instead that $b\ge1$. Use $e=0$ and let $h/s\to(1-2p)/.02$, $g/s\to(b-1)/.02$ for $b>1$. If $b=1$ use the same first ratio and a sufficiently small positive second ratio. These proportions with $s+h+g=n$ are feasible, by rounding $h$ to a multiple of $N-1$ and adjusting $s$. In either case all three counts are of order $n$.

In the limit the logarithm of (4), divided by $s$, is bounded above by
$$
        \frac{h}{s}\ln\sqrt{AB'}+\frac{g}{s}\ln(2(1-p))
$$
with the limiting ratios understood. For $b>1$ this is strictly negative. Indeed $\sqrt{AB'}<2-b$, $\ln(2-b)\le -(b-1)$ and $\ln(2(1-p))\le1-2p$. For $b=1$ it is also negative by the small choice of $g/s$. The corresponding limiting logarithm for a guard is negative since $\ln(2p)<-(1-2p)$ and $\ln(1.02)<.02$. For (5) use $\ln b+ (g/s)\ln(.98)<0$ since $\ln(.98)<-.02$. Reserves for repetitions also have negative rate. This proves failure with probability tending to one.

**Second, $AB'\ge1$.** Now suppose $b<1$ and $AB'<1$. Take $e=g=0$ and $h=N-1$, with each nonzero type in $S$ used once. Equation (4) is at most $(\sqrt{AB'})^{N-1}$ times a constant, since $A<B'$. All other ratios are exponentially small in $n$. This proves the assertion.

**Third, $\alpha\le\alpha_*$.** If $\rho\ge1/4$, this follows from $AB'\ge1$ and $4(1-\alpha_*)(1-\alpha_*/4)=1$. In that case equality forces $\rho=1/4$. Suppose $\rho<1/4$ and $\alpha\ge\alpha_*$. Write
$$
 t=-\log_2\rho>2,\qquad x=-\log_2 A>0,\quad y=\log_2 B'.
$$
Then $y<x(t-1)$. Indeed at $t=2$ the weak inequality holds by the defining equality for $\alpha_*$ and monotonicity in $\alpha$. As $t$ increases the derivative of $y$ with respect to $t$ is $\alpha 2^{-t}/(1-\alpha 2^{-t})\le1/3<x$.

Take a positive rational $\tau$ just above $1/x$, so that
$$
                1-\tau x<0,\qquad 1-t/2+\tau(y-x)/2<0.
$$
Take $g=0$ and $e,h$ to be $N-1$ times the denominator and numerator of $\tau$ respectively. Use each type and difference equally often as above. If $v_i$ is orthogonal to $S$, the binary logarithm of (4) divided by $e$ is $1-\tau x$. Otherwise it tends uniformly to $1-t/2+\tau(y-x)/2$. Thus (4) decays exponentially in $N$, while the other ratios decay exponentially in $n$ since $e,h=o(n)$ and $b<1$. This proves the claim.

## Necessary dimension bound

Suppose now that $a>L=\log_2(2\alpha)$ and $b<1$. Put $k'=\lceil 3\log_2 n\rceil$ and fix a subspace $W\subset V$ of codimension $k'$. Choose all $n$ targets in independent uniform teams conditioned on $v_j\in W$, one player of vector zero from the first tag of each chosen team. Each team vector falls in $W$ under the original uniform law with probability $2^{-k'}+O(n^{-4})$, by averaging the characters $(-1)^{v_j^Tz}$ over $z\in W^\perp$. Thus the pool contains $\Omega(m/n^3)$ teams, and repeated teams have probability $o(1)$. For $z\notin W^\perp$, the conditional mean of $(-1)^{v_j^Tz}$ is $O(n^{-1})$ by the same calculation with $z+W^\perp$.

Given distinct teams, in a main candidate tag the vector of all tested indices depends on $x$ only modulo $W^\perp$. Ignoring a possible target in the same team, each such index vector succeeds with probability at most $2^{1-n}$. Summing over the at most $H/2^{k'}$ cosets in each candidate tag and all tags gives success probability $O(n^2/2^{k'})=o(1)$. The guards and repetition reserves have exponentially small total chance since $p,p_0<1/2$. Averaging as in (5), the expected number of successful hyperplane reserves on distinct teams is at most
$$
                  \frac{2^{k'}}{H}(2\alpha)^n+
                                 \big(b+O(n^{-1})\big)^n=o(1).
$$
This distinguishes types in $W^\perp$ from those outside it. Both terms vanish since $a>L$ and $b<1$, proving (3).

## Checks

Run `make matched` with Python 3.10+ for the [program](matched.py) and [recorded output](matched.txt). The numerical threshold in (1) can be bounded with rational arithmetic. The finite examples test the subspace calculations separately from the asymptotic proof.

OpenAI Codex (GPT-6) developed and drafted this argument under the submitter's direction.
