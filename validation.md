# Finite checks for the random tournament argument

Tony Montero Canete · 28 December 2026 · [Erdős problem 902](https://erdosproblemaday.com/problem/902)

Run `python3 typical.py` from this directory with Python 3.10 or later. The script uses the standard library, has no random inputs and writes its results to standard output. [typical.txt](typical.txt) records a complete run. The checks concern the counting identities and threshold calculations in [typical.md](typical.md). They do not prove concentration or a lower bound for all tournaments.

## Exact event probabilities

A bit in a truth table represents one assignment of all games. Complementary directions use a bit column and its complement. In the directed model they use two independent columns. Diagonal bits are always zero. The script enumerates every labelled tournament for $1\le M\le6$ and every directed assignment for $1\le M\le5$, taking all $1\le j\le M$, $0\le m\le M$ and $0\le k\le\min(m,M-m)$. It also enumerates every tournament at $M=7$, $j=2$.

For a prescribed $m$-set $B$, the fraction of assignments missing each test $T$ agrees with $(1-2^{-j})^{m-|B\cap T|}$. Summing gives $\mu_m$. For a second set $B'$ at distance $k=|B'\setminus B|$, the script checks the fraction satisfying each individual test for both sets against inclusion-exclusion. Multiplying these fractions gives the model with independent copies across tests. The script checks that the directed probability dominates both this product and the tournament probability wherever all three models were enumerated.

For an independent count of the first two moments, the script adds the success indicators over all $B$ using binary addition in parallel over assignments. The resulting integer $Z_m$ at each assignment gives both moments directly. These agree with the counts from prescribed sets, including the identity underlying (10)

$$
\mathbb E Z_m^2=\binom Mm \sum_k\binom mk\binom{M-m}k\Pr(E_B\cap E_{B'}).
$$

The probability in each summand is for one fixed pair at distance $k$. Taking $k=0$ gives the single-set probability. These checks use integers and exact fractions.

### A nonzero joint probability for tests of size two

Of the $2^{21}$ tournaments on seven vertices, exactly $240$ satisfy $S_2$. For eight vertices and a prescribed seven-set $B$, success requires one of these induced tournaments. Extending each by all $128$ possible orientations at the new vertex therefore counts all relevant assignments. The counts for $E_B$ and for $E_B\cap E_{B'}$ with $k=1$ are respectively $15\,360$ and $480$ out of $2^{28}$.

There is a second way to check the extension counts. In a successful seven-set, every vertex has at least three predecessors, since its predecessors must beat every singleton among themselves. Regularity follows by averaging. The seven triples of predecessors intersect pairwise by $S_2$. Each vertex belongs to three triples, so the sum of pairwise intersection sizes is $7\binom32=21$, forcing each intersection to have size one.

The vertices beating the new vertex must meet every triple. A set of size at most two misses a triple. Among the sets of size three, $\binom73-7\cdot4=7$ work, since a four-element complement contains at most one triple. Of size four, $\binom74-7=28$ work. All larger sets work, giving $7+28+21+7+1=64$ extensions. For the joint event, the two induced tournaments must both be regular. Thus the new vertex must play the six common vertices just as the replaced vertex did. Either orientation between the two remaining vertices works, since a predecessor of the replaced vertex beats both. This gives two extensions.

## Merging copies of a directed bit

For $M=4$, $j=2$, each directed bit has exactly two eligible test copies. The script merges the twelve pairs in lexicographic order, once for a single four-set and once for two three-sets at distance one. For each merge it enumerates all assignments to the other bits. For the four success indicators obtained by fixing the pair, it checks monotonicity and $f_{00}=f_{01}\land f_{10}$ on every assignment. If only $f_{11}$ holds, the conditional probability increases from $1/4$ to $1/2$. Otherwise it stays fixed.

The transcript gives the count of such pivotal assignments, the exact increment and the new probability at each step. The single-set probability rises from $117649/16777216$ to $115/4096$. The joint probability rises from $7/65536$ to $1/1024$. Each starting value is checked against the product over tests and each endpoint against a separate enumeration of the directed model.

## Certified threshold examples

For $M=2^N$ put $F(m)=H_m-\mu_m$. The last table in the transcript gives an upper bound on $F(a_j-1)$ and lower bounds on $F(a_j)$ and $F(a_j+1)$. The script checks the first bound is below $-N$, the second at least $-N$ and the third at least $N$. Monotonicity up to $M/2$ certifies the first crossing. The examples include the upper limit $j=N-14\log_2N$ for both $N=128$ and $256$.

The binary search uses approximations only to propose the integer. Final checks use the following bounds. Write
$$
L=M\ln M-m\ln m-(M-m)\ln(M-m).
$$
A binomial variable with parameters $M,m/M$ has a mode at $m$. Its mass there is $\exp(H_m-L)$, between $1/(M+1)$ and $1$. Thus $L-\ln(M+1)\le H_m\le L$.

For $S=|B\cap T|$ with $T$ uniform, set $t=1/(2^j-1)$ and $r=1-2^{-j}$. Expanding the generating function gives
$$
1\le\frac{\mu_m}{\binom Mj r^m}
=\mathbb E(1+t)^S
=\sum_{h=0}^j\binom jh\frac{\binom mh}{\binom Mh}t^h
\le (1+tm/M)^j\le\exp(jtm/M).
$$
This avoids a loss of several integer steps from bounding $S$ by $j$ alone.

The script computes $\binom Mj$ as an exact integer and $r$ as a terminating decimal. For the final bounds it uses $N+16$ decimal digits, enlarging each correctly rounded logarithm and exponential by one representable step in the required direction. All other arithmetic in the bounds uses directed rounding. The reported integers bound the deterministic score. They give no finite-order guarantee on the probability in (2).

OpenAI Codex (GPT-6) developed and drafted this argument under the submitter's direction.
