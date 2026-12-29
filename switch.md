# Opposite answers to Schütte's problem with identical counts for every pair

Tony Montero Canete · 29 December 2026 · [Erdős problem 902](https://erdosproblemaday.com/problem/902)

A tournament of order $M\ge n$ has $S_n$ if every $n$ players have a common predecessor. Let $f(n)$ denote the least such order. For a tournament let $A$ be the binary win matrix, with zero diagonal. Thus $AA^T$ records the number of common wins for each pair of rows, including the individual scores on the diagonal.

**Theorem.** For every $n\ge3$ there are two tournaments on the same labelled vertex set of order
$$
                               f(n)+17
$$
with all of the following properties.

* One has $S_n$ and the other fails it.
* Their matrices $AA^T$ agree entry by entry, as do their matrices $A^TA$.
* The only changed games are the 75 between three groups of five players.

In particular any function of all these pair counts takes identical values on a positive and a negative example within a constant of the minimum order. This limits approaches based on [the spectrum of game results](spectral.md). It does not determine the order of growth of $f(n)$.

## Four tests in the original tournament

Start with any tournament $Z$ with $S_n$ and an $n$-set with a **unique** common predecessor $p$. Such a set exists in any tournament of order $f(n)$. Indeed $f(n)\ge n+1$, and deleting any player $p$ leaves at least $n$ players but destroys $S_n$. A set witnessing that failure has $p$ as its only predecessor before deletion.

Write the $n$-set as $F\cup\{v_1,v_2,v_3\}$, with $|F|=n-3$, and let $D$ be the players beating all of $F$. If $F$ is empty, $D=Z$. For every $z\in D\setminus\{p\}$ choose an index $i(z)\in\{1,2,3\}$ for which $z$ does not beat $v_{i(z)}$. This includes the possibility of equality with that player. The four players $p,v_1,v_2,v_3$ will be used to replace new targets when applying $S_n$ in $Z$.

## The fifteen new players

Use three disjoint blocks $P,Q,R$ of five new players each. Each block has indices $0,\ldots,4$, with a player beating the next two cyclically. Write $X$ for their union and put
$$
                         E=\{P_0,P_2,Q_0\}.
$$
In the negative example orient the blocks $P\to Q\to R\to P$, with all 25 games agreeing at each arrow. Reverse all three arrows in the positive example, leaving the individual blocks unchanged. Inside $X$, the set $E$ has no predecessor in the negative example. No member of $P$ beats both listed members of $P$, no member of $Q$ beats $P$ and no member of $R$ beats $Q$. In the positive example $Q_4$ beats all of $E$.

Use four disjoint triples, each with one player per block,
$$
 \begin{split}
   T_0&=\{P_4,Q_4,R_4\},  &T_1&=\{P_0,Q_1,R_1\},\\
   T_2&=\{P_2,Q_2,R_2\},  &T_3&=\{P_1,Q_0,R_0\}.
 \end{split}
$$
In particular $T_0$ avoids $E$ and each of the others meets $E$.

## Joining the two parts

Keep a single copy of each original $z\ne p$ and replace $p$ by three copies indexed by $e\in E$. Copies of different original players play according to their originals. Use any fixed tournament on the copies of $p$. For each copy specify which members of $X$ beat it, with the copy winning every other game against $X$.

* For $z\ne p$ use the union of $T_0$ if $p$ beats $z$, and $T_{i(z)}$ if $z\in D\setminus\{p\}$. An inapplicable condition contributes the empty set.
* For the copy of $p$ indexed by $e$, use $e$ and the two members of $T_0$ outside the block of $e$.

These rules are identical in both tournaments. Each outside player loses to equally many members of each block. This uses the disjointness of the triples. The order has increased by $15+2=17$.

## Checking all lists

In the negative example use the copies of $F$ together with $E$. No member of $X$ beats $E$. An original outside $D$ fails at some member of $F$. Each original in $D\setminus\{p\}$ misses a member of $E$ by its choice of triple, and each copy of $p$ misses its own $e$. Thus $S_n$ fails.

In the positive example consider any $n$-set. Let $S$ be its intersection with $X$ and form a list $L$ in $Z$ from the originals of all its other members, retaining repetitions. This has length $n-|S|$.

* For $|S|\ge4$ append all four of $p,v_1,v_2,v_3$ to $L$.
* For $|S|\le3$ append $p$ if $S$ meets $T_0$, and $v_i$ for each $1\le i\le3$ for which $S$ meets $T_i$.

The augmented list has length at most $n$, by disjointness in the second case. Choose a common predecessor $z$ in $Z$ by padding the distinct entries if necessary. Every copy of $z$ beats all the listed copies, since $z$ differs from every original in $L$.

1. If $z\ne p$, its copy beats $S$. Indeed, if $T_0$ meets $S$ we have $z\to p$, so $T_0$ was not used against $z$. If $z\in D\setminus\{p\}$, the triple $T_{i(z)}$ cannot meet $S$, since otherwise $z$ would beat $v_{i(z)}$.
2. If $z=p$, then $|S|\le3$ and $S$ avoids $T_0$, since the augmented list cannot contain $p$. If $S\ne E$, choose $e\in E\setminus S$. Its copy of $p$ beats all of $S$.
3. Finally suppose $z=p$ and $S=E$. The player $Q_4$ beats $E$ in the positive example. It also beats every listed copy, since $p$ beats every original in $L$ and $Q_4\in T_0$. This completes the verification.

## What all pair counts preserve

A core player has seven wins in $X$. Two distinct players of the same block have five common wins outside their block in $X$, plus unchanged internal common wins. Players of different blocks have exactly two common wins there, the internal wins of the player in the losing block. These counts are independent of the orientation between blocks. For an outside row the set it beats in $X$ has the same size in all three blocks. Its intersection with the wins of a fixed core row therefore has unchanged size, because only the choice of a full block changes. The games off the core square agree. This proves equality of $AA^T$. Since $A+A^T=\mathbf J-\mathrm{Id}$ with $\mathbf J$ the all-ones matrix, subtracting the two products gives $A^TA-AA^T=\mathbf J A-A\mathbf J$. Column scores are the complements of row scores among the other players, so the difference is determined as well.

Here is a consequence for arbitrary orders of observation. Sample a common ordered list of $b$ independent uniform opponents and record for each row its binary string of wins, scoring a self-game as zero. For any two fixed rows their joint distribution on these strings is identical in the two examples. Indeed for scores $d_i,d_j$, overlap $c$ and order $M$, the counts for $11,10,01,00$ are respectively $c,d_i-c,d_j-c,M-d_i-d_j+c$. The same holds for sampling without replacement up to the tournament order by using these counts without replacement. Thus even after applying arbitrary fixed functions to the strings of individual rows, **all their pairwise moments** are unchanged. This works for every admissible $b$ and for arbitrary fixed weights on the rows, including weights obtained by conditioning on any fixed channel from the row identity with the same prior and independent of the opponents. In particular every population Gram matrix of these row features, using inner products in the space of square integrable functions under the uniform sampling law, has the same spectrum in both examples.

The uniform opponent law and the binary scoring convention matter. For example, the sampling law in the spectral bound may be nonuniform and that bound allows arbitrary diagonals. The claim does not include choosing an opponent in response to the observed outcomes, recording its identity, or observing the joint distribution of three or more rows.

## Why triples suffice

In contrast to the pair counts, counts of common wins for all sets of **at most three** rows determine every common-win count, and hence $S_n$ for every $n$. There is an elementary reconstruction.

Append an all-ones row to $A$ and write $v_i$ for the resulting rows as functions of the column, with $v_0=\mathbf1$ for the appended row. The rows span the full real coordinate space. Indeed $Ax=0$ and $\mathbf1^T x=0$ imply
$$
          0=x^T(A+A^T)x=(\mathbf1^T x)^2-\|x\|^2
$$
and therefore $x=0$. From the Gram matrix choose a basis of rows indexed by $I$, and write $G$ for its Gram matrix. All these entries are known from counts of at most two rows and the order. The coefficient vector of the coordinatewise product $v_i v_j$ in this basis is
$$
                  G^{-1}\big(\langle v_k,v_i v_j\rangle\big)_{k\in I}.
$$
The vector on the right before inversion uses only the supplied counts, since repeated binary factors may be dropped. This determines multiplication by every row on the full space. Start from $v_0$, multiply by any desired list of rows, and take the inner product with $v_0$ to obtain their common-win count. Applying this also to products involving $\mathbf1-v_i$ recovers the multiplicity of every binary column. Thus only column order can remain undetermined. Permuting columns preserves the condition that every $n$ columns have a common one. Interchanging the roles of the rows and columns also gives all common-predecessor counts from common-predecessor counts through order three.

The two examples above show that the passage from two to three rows makes a difference at every $n\ge3$, even at orders arbitrarily close in ratio to the minimum as $n$ grows. The reconstruction is algebraic and makes no claim of an efficient search over all $n$-sets.

## Checks

Run `make switch` with Python 3.10+ for [the program](switch.py) and [output](switch.txt). We start from the Paley tournaments on 19, 67 and 331 vertices. Their required properties are checked using translations and multiplication by nonzero squares to normalize an arc. The program compares both Gram matrices, checks a negative list, and tests the positive argument by ranging over core subsets and all possible winning originals. For the first two orders it also checks every positive list directly. For the first order it reconstructs successive counts by rational matrix inversion. These examples need a critical set in the base tournament, with no assumption that its order is minimum.

OpenAI Codex (GPT-6) developed and drafted this argument under the submitter's direction.
