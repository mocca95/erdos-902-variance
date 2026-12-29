# Using guard maps to bound the order of Schütte tournaments

Tony Montero Canete · 29 December 2026 · [Erdős problem 902](https://erdosproblemaday.com/problem/902)

A tournament of order at least $n$ has $S_n$ if every $n$ players have a common predecessor. For its minimum possible order $f(n)\ge n$ we obtain
$$
     \limsup_n\frac{f(n)}{n^2 2^n}\le .42699 .
$$
In particular $f(n)\le .427\,n^2 2^n$ for all sufficiently large $n$. The order of growth remains open.

We extend the [whole-team construction](whole.md). A hyperplane reserve beats a guard with high probability exactly when the guard's map kills its direction. Thus a listed guard either helps separate two candidates, or contributes to the screening test for their difference. We can then use many guards winning on average against hyperplane reserves. This permits stronger reserves. When few reserves are listed we use a quadratic lower bound on the arithmetic mean of the main candidates' success probabilities.

## Players

Take $n$ sufficiently large. Use
$$
 a=.623,\quad C=.42419,\quad D=.0028,\quad b=4.08,\quad
 \alpha=.7701,\quad \beta=.0001,\quad
 \lambda=10^{-7},\quad c=10^{-9},\quad \rho=10^{-13},\quad \delta=10^{-15}.
$$
Put $d=\lfloor an\rfloor$, $V=\mathbb F_2^d$, $H=2^d$, $m=\lceil 2^{\rho n}\rceil$, $R=\lfloor Cn^2 2^n/(mH)\rfloor$. Main players $(i,j,x)$ have team $i\in[m]$, tag $(i,j)$, $j\in[R]$, and label $x\in V$. Each team has a common fixed vector $v_i\in V$. For every pair of tags on teams $i<i'$ take a binary table $(b_0,b_1)$ with probabilities $(.15,.35,.35,.15)$ for $00,01,10,11$. The first player beats the second when $b_{v_{i'}^Tx-v_i^T x'}=1$. Games within teams are arbitrary.

* $2^n$ team reserves each have one fair result per main team.
* For every $z\in V\setminus\{0\}$, $2^n/H$ hyperplane reserves of type $z$ each beat a main tag with probability $\alpha$ if $v_i^T z=0$, and $\beta$ otherwise.
* There are $\lfloor Dn^2 2^n\rfloor$ guards of class $G$ and $2^n$ each of classes $B,T$. A guard $u$ uses a random linear map $A_u$ into a binary vector space of dimension $4$ for class $G$, $k=\lceil n^{1/4}\rceil$ for $B,T$. For each index $(u,i,j,A_u x)$ a guard of class $F$ beats the main player with probability $(1-q_F)/2$ where
$$
 q_G=b/n,\qquad q_B=.000016,\qquad q_T=10^{-9}\delta .
$$

Each type-$z$ hyperplane reserve beats guard $u$ with probability $\alpha$ if $A_u z=0$ and $\beta$ otherwise. Class $B$ beats $G$ with probability $(1+.0002)/2$. Class $T$ beats team reserves with probability $(1+10^{-8})/2$. All other unspecified games are fair. Draw uniform independent maps, then all game choices independently at distinct indices given the maps, treating each table as one choice. The total order $M$ is $(C+D+o(1))n^2 2^n$.

## Uniform estimates

For sets $S$ of at most $n$ teams activate each independently with probability $.7$. Write $W_z(S)$ for the probability of at least $.7|S|-n^{3/4}$ activations with every active vector perpendicular to $z$. Choose team vectors with two properties.

1. For each nonzero $z$, the fraction of team vectors perpendicular to $z$ is $1/2+O(n^{-5})$.
2. With $l=\lceil cn\rceil$, after removing at most $2^l$ exceptional nonzero directions depending on $S$,
$$
          \sum_{\rm remaining} W_z(S)\le H2^{-.7|S|+.003n}.
$$

Indeed for independent uniform vectors the first follows by Hoeffding. For fixed $S$ a weight has expectation at most $2^{-.7|S|+n^{3/4}}$ by conditioning on the active set. Weights on linearly independent directions are independent, each being a function of its column of evaluations. The expected sum of products over ordered independent $l$-tuples is at most $(H2^{-.7|S|+n^{3/4}})^l$. If deleting the $2^l$ heaviest directions does not suffice, after every shorter independent prefix the sum outside its span exceeds the desired bound. Iteration lower bounds the sum of products by its $l$th power. Markov's inequality and a union bound cost at most $(m+1)^n 2^{-l(.003n-n^{3/4})}=o(1)$.

For the $B,T$ maps jointly, with $r=\lceil n^{.9}\rceil$, require for every set $U$ of at most $n$ such guards
$$
        \#\{z:\#\{u\in U:A_u z=0\}\ge r\}\le 2^r .
$$
A failure requires $r$ independent directions each killed by $r$ specified maps in one such set, of probability in total at most $(n+1)2^{n(n+1)}H^r 2^{nr-kr^2}=o(1)$.

For each set $P$ of at most $\delta n$ team reserves require that the teams beating all of $P$ number $(1+o(1))m2^{-|P|}$, and still satisfy property 1, even after deleting any $n$ teams. This holds with probability $1-o(1)$ by multiplicative Chernoff with relative tolerance $n^{-5}$ applied to the total and perpendicular counts, with means at least $2^{(\rho-\delta)n}/3$. There are at most $2^{O(n^2)}$ tests. Pay the probabilities of bad maps and bad team games just once.

## Preliminary screens

Let an ordered list of $n$ distinct players include $u$ team reserves (set $P$), $t$ hyperplane reserves, and $g,y,h$ guards in classes $G,B,T$ respectively. Test guards outside the list without conditioning on their maps. Distinct candidate guards have independent trials. Given its map, a guard has at most $n$ distinct games against main targets. The logarithm of its probability against a hyperplane reserve relative to $1/2$ has mean at least
$$
       (15/16)\ln(2(1-\beta))+(1/16)\ln(2(1-\alpha))>.6.
$$
This holds because the chance of killing any given nonzero direction is at most $1/16$. By Jensen, a lower bound for each guard's success probability is $2^{-n}(1-q_F)^n e^{.6t}$ times the following class-dependent factor
$$
         G:\ e^{-\kappa y},\qquad B:\ (1+.0002)^g,\qquad
         T:\ (1+10^{-8})^u,\qquad \kappa=-\ln(1-.0002).
$$
Hence $T$ handles $u+t\ge\delta n$ and $B$ handles $g\ge .09n$, with exponentially many expected successes. If $.6t-\kappa y>9.6$, class $G$ gives expected successes at least $(D e^{9.6-b}-o(1))n^2$, where $D e^{9.6-b}>.698>\ln 2$. The failure probabilities are summable over $M^n$ lists. It remains to consider
$$
       u+t<\delta n,\qquad g<.09n,\qquad .6t-\kappa y\le9.6.          \tag{1}
$$

Now condition on all guard maps satisfying the uniform estimate. Write $E,e$ for the number of listed main players minus respectively the number of their distinct teams and distinct tags. Eligible team reserves have independent trials with probability $2^{-n}2^E(1-10^{-8})^h$. Let $D_z$ count listed main tags with $v_i^T z\ne0$, plus all listed guards with $A_u z\ne0$ (using the appropriate guard index). Eligible type-$z$ reserves have independent trials with probability
$$
 2^{-n} 2^{e+L(n-u-t-e)-K D_z},\qquad
 L=\log_2(2\alpha)>.6231,\quad K=\log_2(\alpha/\beta)<13 .
$$
Thus except for failures of probability at most $\exp(-n^4/2)$ per list we need handle only
$$
 E\le -h\log_2(1-10^{-8})+4\log_2 n,\qquad
 e+L(n-u-t-e)-KD_z\le d+4\log_2 n\quad(z\ne0).                      \tag{2}
$$
In particular $2E<\lambda n$ and $D_z>5\lambda n$ for large $n$. These restrictions use the list and maps only. No preliminary test failures are conditioned upon.

## Second moment within a tag

Condition also on the whole array of team-reserve games with main teams satisfying the stated estimates. Retain the unoccupied main teams beating all of $P$. Let $S$ be the teams containing exactly one listed main player. Write $b_z$ for the number of listed guards separating $z$ (their maps do not kill $z$). Then
$$
 |S|\ge n-u-t-g-y-h-2E,\qquad
 \#\{i\in S:v_i^T z\ne0\}+b_z>4\lambda n.
$$

For a fixed label $x$ on a retained tag of team $i$ let $E_x$ denote success and $p_i$ its probability. Write $f_i$ for the number of listed main tags with both values of $v_i^T x'$ present on the listed labels $x'$. Write $p_{iw}$ for the main win probability against a listed hyperplane reserve $w$. Then
$$
 p_i=2^{-n+u+e}(.3)^{f_i}(1+b/n)^g(1+q_B)^y(1+q_T)^h
                      \prod_w(2p_{iw}).
$$
Indeed, a double projection requires an extra table entry with conditional probability $.3$.

Call a team of $S$ active when its table against this tag is nonconstant. Given $E_x$ these activations are independent with probability $.7$. Let $Q$ require at least $.7|S|-n^{3/4}$ activations, with conditional probability $1-o(1)$ by Hoeffding. A second winner $x+z$ must be perpendicular in its difference to every active team, and win fresh games against the separating guards. Since all the main win probabilities against guards are at most $2^{-.99}$, we obtain
$$
      \sum_{z\ne0}\Pr(Q\cap E_{x+z}\mid E_x)
                \le T_*:=\sum_{z\ne0}W_z(S)2^{-.99 b_z}.
$$
When $y+h\le .001n$, the exceptional directions in property 2 contribute at most $2^l 2^{-.99(4\lambda n)}$, since $W_z(S)\le(.3)^{\#\{i\in S:v_i^Tz\ne0\}}$. The others give an exponentially small sum since $|S|>.908 n$. For $y+h>.001n$ the $B,T$ map estimate yields
$$
 T_*\le 2^r+2^{-.99(y+h-r)}
                  (2^l+H2^{-.7|S|+.003n})\le 2^{o(n)}
$$
using $|S|>.909n-y-h$. By Cauchy–Schwarz on $\mathbf1_Q\sum_x\mathbf1_{E_x}$ the probability of at least one success in the tag is at least $(1-o(1))Hp_i/(1+T_*)$.

## A uniform lower bound for the arithmetic mean

For a uniformly selected retained team let $\chi_z=(-1)^{v_i^T z}$. Every nonzero character has mean $O(n^{-5})$. Let $X$ be the sum of the $t$ characters of the listed hyperplane directions, and $Y$ the sum of the $j$ characters of the nonzero label differences from listed tags of multiplicity exactly two. Each tag of multiplicity at least three contributes a factor at least $4(.3)>1$ to $2^e(.3)^{f_i}$. Thus
$$
 2^e(.3)^{f_i}\prod_w (2p_{iw})
 \ge \exp(-\eta t+\xi j-\gamma Z),\qquad Z=X-\sigma Y,
$$
where
$$
 \eta=-\ln(2\sqrt{(1-\alpha)(1-\beta)})<.042,\quad
 \xi=\ln(2\sqrt{.3})>.091,\quad
 \gamma=\tfrac12\ln((1-\beta)/(1-\alpha))>.734,\quad
 \sigma=-\ln(.3)/(2\gamma)<.83 .
$$
We show
$$
    \ln\mathbb E\exp(\xi j-\gamma Z)\ge .042\min(t,16)-o(1).          \tag{3}
$$
For $j\ge \min(t,16)/2$ Jensen suffices since $\mathbb E Z=o(1)$. For $t=1,j=0$ the expectation is $\cosh(\gamma)+o(1)$, also sufficient.

Let $t\ge2$ and $j<\min(t,16)/2$. We have $Z\le U=t+\sigma j$. With $a_z,d_z$ the multiplicities in $X,Y$ respectively, character multiplication gives
$$
 \mathbb E Z^2=\sum_z (a_z-\sigma d_z)^2+O(n^{-3})
       \ge t-(\sigma+1/4)j-O(n^{-3})=Us-O(n^{-3}),
$$
where $s=(t-(\sigma+1/4)j)/U\in(0,1]$. This uses $x^2\ge x-1/4$ whenever $d_z>0$ and $a_z^2\ge a_z$ otherwise. Interpolate $e^{-\gamma x}$ by a quadratic at $-s$ (double) and $U$. The quadratic is a lower bound on $x\le U$ by the negative third derivative and the interpolation remainder. Its coefficients are uniformly bounded and its quadratic coefficient is positive by strict convexity. Evaluating its expectation using the mean-zero law supported on $-s,U$ with second moment $Us$ gives
$$
 \mathbb E e^{-\gamma Z}\ge
             \frac{Ue^{\gamma s}+se^{-\gamma U}}{U+s}-o(1).
$$
For $2\le t\le15$, the logarithm in (3) is therefore at least
$$
     .091j+(.734-1/t)(1-1.91j/t)-o(1)
$$
using $\ln(1+s/U)\le s/t$ and $1-s\le1.91j/t$. The linear bound at $j=t/2$ exceeds $.042t$ before the error. At $j=0$ this follows by concavity of $.734-1/t-.042t$ and its endpoint values. For $t\ge16$ the logarithm is at least
$$
    .091j+.734(1-1.91j/t)-\ln(17/16)-o(1)>.672-o(1).
$$
This proves (3). By (1) we have $(t-16)_+\le \kappa y/.6$ and $\ln(1+q_B)>.079\kappa$. Consequently
$$
   -\eta t+.042\min(t,16)+y\ln(1+q_B)+h\ln(1+q_T)
                \ge .009\kappa y + h\ln(1+q_T).
$$

## Counting lists

The main tests for distinct retained tags are independent under the stated conditioning. The number of retained teams cancels the factor $2^u$ in $p_i$ up to relative error $o(1)$. Combining (3) and the tag estimate bounds the probability of no main success by
$$
 \exp\left(-(C-o(1))n^2 (1+b/n)^g
                 \frac{\exp(.009\kappa y+h\ln(1+q_T))}{1+T_*}\right).
$$
For $y+h>\sqrt n$ the displayed fraction tends to infinity uniformly by the two ranges for $T_*$. Sum over $M^n$ lists.

For $y+h\le\sqrt n$ and fixed guard counts the failure probability is at most $\exp(-(C-o(1))n^2 e^{bg/n})$. Work separately on each fixed set of listed guards. Translate main targets on team $i$ by $W v_i$, where $W$ is a binary $d$ by $d$ matrix with $A_u W^T=0$ for every listed guard. Match main candidates on team $i'$ by adding $W^T v_{i'}$. This preserves every required main table index because the changes cancel, preserves the main candidates' indices against listed guards, and fixes the tag and team indices against reserves. Conditions (1), (2) and failure of the main tests are invariant. The stabilizer is trivial. Indeed if $W$ fixes the ordered list, every row annihilates the listed team vectors and belongs to the kernel of every listed guard map, so any nonzero row would contradict (2). If $A$ stacks the listed maps, every row of $W$ can be chosen independently in $\ker A$. Thus each orbit has size $2^{d(d-\operatorname{rank} A)}$, at least $2^{d^2-d(4g+k\sqrt n)}$. The logarithm of the union bound for fixed counts, divided by $n^2$, is at most
$$
         (1-a^2+4ag/n)\ln2-Ce^{bg/n}+o(1).
$$
It is uniformly negative since $C>(1-a^2)\ln 2$, $b>4a/(1-a^2)$ and $e^x\ge1+x$. There are polynomially many counts. Adding the preliminary errors proves the bound.


## Checks

Run `make guardmaps` with Python 3.10+ for [the program](guardmaps.py) and [output](guardmaps.txt). The numerical comparisons use rational intervals. The finite examples test the arithmetic mean, guard maps, joint successes and translation identities separately from the asymptotic proof.

OpenAI Codex (GPT-6) developed and drafted this argument under the submitter's direction.
