# A rigidity condition for triangular team tournaments

Tony Montero Canete · 27 December 2026 · [Erdős problem 902](https://erdosproblemaday.com/problem/902)

## Statement

Let `m = n + o(n)` as `n → ∞`. The vertices of a tournament are partitioned into `m` teams, each consisting of all binary words indexed by the other teams. Within each team the tournament is arbitrary. For every team `i` order the other teams by a permutation `π_i` with ranks `1,...,m−1`. Set `π_i(i)=0`.

For distinct teams `i,j`, the bit indicating a win of `(i,x)` over `(j,y)` is

    x_j ⊕ y_i ⊕ F_ij(x restricted to P_ij, y restricted to P_ji).

Here `P_ij` consists of the coordinates before `j` in order `i`, together with a fixed set `E_ij` of at most `b=o(n)` other coordinates, excluding `i,j`. There is no restriction on the functions apart from complementarity under reversal. The sets of extra coordinates can be entirely unrelated from one game to the next.

**Theorem.** Suppose every set of `n` vertices has a common predecessor. There is a numbering `p_i` of the teams by `0,...,m−1` and an integer `a` such that, writing `[·]_m` for the least nonnegative residue,

    ∑_{i,j} |π_i(j) − [p_i+p_j+a]_m| = o(m³).

Thus all but a vanishing fraction of entries have sublinear error after an appropriate common relabeling. Ordinary cyclic orders `π_i(j)=[j−i]_m` are already excluded by the first step of the proof. The exceptional order suggested by the theorem runs in the same direction in every row, with the start moving in the opposite direction.

This is a necessary condition. It leaves open the case of the exceptional orders and does not establish a general bound on the size of unrestricted tournaments.

## Blocking and random tests

A target is a vertex which the desired predecessor must beat. Repeated targets may be collapsed and padded back to `n`. A target list blocks a team if no vertex of that team beats the entire list.

For any source team `j`, use one base label and one extra label for every team `i` designated for blocking by this source. Require its extra label to agree with the base on `P_ji` and disagree at `i`. The two outcomes against any fixed player in team `i` are opposite. Fill all unconstrained bits and the base with independent fair bits. Further labels may be sampled independently. The constraints on bits are separate at each coordinate.

Let

    L = ⌈3 log₂ m⌉ + 4,    D = ⌈√(mb)⌉,
    H = |m−n| + L + 2b + 2D + 12 = o(m).

Write `e_j(i) = #{h : i ∈ E_jh}`. Each source has at most `D` indices of degree greater than `D`, because the sum of degrees is at most `mb`. This remains true for `b=0`.

Consider a candidate team `i` distinct from the source and not designated for blocking. Among `s` labels of the source there are at least

    s − #{designated h : π_j(h)>π_j(i)} − e_j(i)

with independent fair bits at `i`, even conditional on every other coordinate. Indeed one can discard every extra label tied at `i` to the base. For any fixed candidate word each retained target costs one independent fair bit. Against targets from two sources `j,k` the outcomes use at most `max(π_i(j),π_i(k))+2b` candidate bits. Against a single source they use at most `π_i(j)+b`. Thus whenever the number of retained targets exceeds the corresponding bound by at least `L`, the probability of a surviving candidate in `i` is at most `2^{−L}`, by a union bound over the candidate assignments. All these estimates are unconditional after averaging. A union bound over `m` teams costs less than one.

## One source forces approximate symmetry

Fix a team `j` supplying `n−2` targets. A pair from an arbitrary other team blocks `j`. Process all `i ≠ j` in decreasing order of `π_j(i)`. If `q` previous teams have been designated for blocking, designate `i` as well whenever

    e_j(i)>D   or   π_i(j) ≥ m−H−q.

If at most `n−3` teams were designated, fill the `n−2` labels as above. Every undesignated team has enough independent tests, since only previously designated teams can cause losses through the prefix. This contradicts the assumed property. Thus at least `n−2` teams were designated. In particular `m≥n−1` is necessary.

Since `q≤m−1−π_j(i)`, every designation except those of high degree satisfies `π_i(j)≥π_j(i)−H`. At most `O(H)` indices in any row are exceptions. Summing the negative differences and interchanging the team indices yields

    ∑_{i,j} |π_j(i)−π_i(j)| = O(m²H) = o(m³).                 (1)

For ordinary cyclic orders the absolute differences for a fixed row are `|2r−m|` at ranks `1≤r<m`, contradicting (1).

## Two sources force almost no reversed triples

Use distinct source teams `j,k` and `3≤K≤n−3`. Place `n−K` targets in `j` and `K` in `k`. Reserve two labels of each to block the other. The remaining `n−K−2` in `j` are independent. In `k` reserve a further label as the base.

For `i∉{j,k}` put

    a_i=m−π_i(j),    b_i=m−π_i(k),
    A_i=m−π_j(i),    B_i=m−π_k(i).

Define `A_i,B_i` also at the source indices using the diagonal convention. Each is a permutation of `1,...,m`. Restrict attention to

    T_K = {i∉{j,k} : a_i≤K+H}.

The other teams already have enough tests from `j` alone. Process `T_K` in increasing order of `B_i`. With `q` previous designations in this process, designate `i` for blocking by `k` whenever

    e_k(i)>D   or   min(a_i,b_i)≤H+q.

Again, if there were at most `K−3` designations, the reserved base and extra labels in `k` would suffice. Every undesignated member of `T_K` would have at least `n−4−q−D` independent tests against at most `m−min(a_i,b_i)+2b` candidate bits. The union bound proves a contradiction. Hence the designated set `Z_K⊆T_K` satisfies `|Z_K|≥K−2`.

We spell out the averaging, since column ranks need not themselves be permutations. Take a sequence of source pairs satisfying

    ∑_i (|a_i−A_i|+|b_i−B_i|) = o(m²),                      (2)

using the diagonal convention for the two omitted indices. All but a fraction tending to zero of ordered source pairs satisfy a common such estimate by (1) and Markov's inequality.

Let `V_K={i:A_i≤K}` and `3≤K≤min(m,n−3)`. For each `i` the membership thresholds for `T_K` and `V_K` differ by at most `|a_i−A_i|+H`, apart from the two source indices. Therefore

    ∑_K |T_K △ V_K| = o(m²),     ∑_K |V_K ∖ Z_K| = o(m²).       (3)

The second conclusion follows from `|Z_K|≥K−2` and `|V_K|=K`.

For a column `i` define

    U_i = #{h : A_h<A_i and B_h>B_i},
    W_i = #{h : A_h>A_i and B_h<B_i},
    C_i = #{h : A_h≤A_i and B_h<B_i}.

Then `min(A_i,B_i)−C_i=1+min(U_i,W_i)`. Fix any `ε>0`. We claim that only `o(m)` columns have `min(U_i,W_i)≥εm`. By (2) we may ignore `o(m)` columns with either rank error greater than `εm/10`, and the two sources and the `o(m)` high-degree indices. For a remaining offending column, `A_i≥εm` and `A_i≤m−εm`. There are at least `εm/5` admissible integers `K` between `A_i` and `A_i+εm/4` for all large `m`. By (3), all but `o(m)` integers in the whole range satisfy `|T_K △ V_K|≤εm/10`. For such an integer the number of previous designations when `i` is processed, if processed at all, is bounded by

    q ≤ C_i+(K−A_i)+|T_K △ V_K|.

Consequently `H+q<min(a_i,b_i)`. Hence `i∈V_K∖Z_K` for all these integers. Summing over the offending columns contradicts (3) unless their number is `o(m)`, proving the claim.

The number of triples with `A_h<A_i<A_t` and `B_h>B_i>B_t` is `∑_i U_i W_i=o(m³)`, by the claim and then `ε→0`. All estimates are uniform for source pairs with a common error bound in (2). Thus two random rows reverse the order of three random distinct columns with probability tending to zero. Reversing both row orders to return from `A,B` to the original ranks preserves this statement.

## A common circular order

For two random distinct columns `i,h`, the fraction of rows putting `i` before `h` is bounded away from zero and one outside a set of pairs of arbitrarily small proportion. More precisely, for any fixed small `δ>0`, all but `O(δ)+o(1)` of these pairs have both fractions at least `δ/4`. Indeed the mean over rows of

    (π_j(i)−π_j(h))/m

is `o(1)` in mean absolute value over pairs by (1), since every row has the same rank sum. The mean over rows of its absolute value is at least `δ` except for an `O(δ)` fraction of pairs. In each row the probability that the absolute difference is less than `2δ` is at most `4δ+O(1/m)`. Markov's inequality bounds the fraction of pairs for which this happens in over half the rows. Each sign then contributes at least `δ/4` to the mean of the absolute value outside an additional `o(1)` fraction.

For a random triple of columns discard the exceptional pairs above. Consider the six frequencies of the linear orders of that triple over the rows. Call an order frequent if its frequency is at least `δ/40`. Every pair appears both ways among frequent orders. Except for `o(1)` of the triples no two frequent orders are reverses of one another, by the reversed-triple estimate and the fixed positive threshold. A reverse-free family on three elements with both directions on every pair consists of the three cyclic shifts of one order. Indeed after including `123`, the reversed order `321` is forbidden. To realize `3` before `1` one must use `231` or `312`. Each of these forces the other to obtain both directions on the remaining pairs without using a reverse.

The total frequency of the other orders is at most `6δ/40`. Thus, letting `δ→0`, two random rows induce the same circular orientation on a random triple with probability `1−o(1)`.

Write `R_ji=π_j(i)/m`. For columns `h≠i`, the clockwise distance `[R_ji−R_jh]_1` in row `j` equals `(1 + c)/m`, where `c` counts the columns strictly between `h` and `i` clockwise. The orientation estimate shows that the mean absolute difference of this quantity between two rows tends to zero, averaging over both rows and both columns. Hence we may fix a reference row `r` and a reference column `h` so that, with `u_i=R_ri` and `v_j=R_jh−R_rh`,

    mean_{i,j} ‖R_ji−v_j−u_i‖ = o(1),

where `‖·‖` denotes distance to the nearest integer. By (1), `mean_{i,j} ‖(v_j−u_j)−(v_i−u_i)‖=o(1)`. Fixing one index by averaging yields a common shift `a/m` modulo one. Set `p_i=m u_i`, a permutation of the required residues. This proves the claimed approximation in circular distance. To obtain ordinary absolute distance, discard predictions within `η` of either endpoint of the unit interval and entries with circular error at least `η`. Their total proportion is `O(η)+o(1)` for fixed `η>0`, since the prediction is uniform on the grid in each row. Let `η→0`.

## Why one source cannot finish the argument

For some rank arrays a single source provably cannot do more. For example, take `m` a power of two and `n=m−1`, number the teams from zero, and let `π_i(j)` be the integer formed by the bitwise xor of the numbers `i,j`. The ranks are symmetric. At rank `d` compare the two players by the sum over the binary field of the two rank-`d` bits, the dot product of their first `d−1` bits in rank order, and a constant chosen complementarily in the two directions. When all targets are in one team, a team at rank `d` is blocked exactly when column `d` of the target-label matrix is outside the binary span of the preceding columns and the all-ones vector. Thus `s≥1` targets from one team can block at most `s−1` outside teams. At least one outside team therefore survives any such list of at most `n` targets. The two-source test excludes these orders. For any three distinct binary words, consider the highest bit splitting the triple and the highest bit splitting the remaining pair. Independent XOR rows reverse the triple exactly if their labels differ at both bits, with probability 1/4. The example explains why an argument using only one team's target prefixes cannot prove a general obstruction.

## Local rigidity at an equal-rank comparison

The following observation applies with no extra coordinates. Suppose `π_i(j)=π_j(i)=d` and write `h=d−1`. A full binary tree of height `h` has the length-`h` words as leaves. Call a collection of leaves complete for this paragraph if in its prefix tree there is exactly one branching vertex at each depth `0,...,h−1`. It then consists of `h+1` leaves. At height zero use the singleton.

**Lemma.** A subset of more than half the leaves contains a complete collection. At exactly half the leaves, the only subsets containing no such collection are sets described by `y_r=g(y_1,...,y_{r−1})` for one coordinate `r`. In particular they have no branching vertex at depth `r−1`.

**Proof.** The assertion is immediate for heights zero and one. For a larger set occupying both root subtrees, a child with more than half its leaves contains a complete collection by induction. Add one leaf in the other child. If only one subtree is occupied at equality, the first bit is fixed. Otherwise both subtrees must have exactly half their leaves and both must fail to contain a complete collection. By induction each has one missing branching level. If they differ, take in one subtree a collection branching once at each of its allowed levels, constructed by retaining the required bit function and branching along a single path at all the free coordinates. In the other subtree choose two leaves which first differ at the level missing from the first one. This produces a complete collection in the full tree. Thus the missing level agrees in both subtrees, giving the asserted function on the full prefix. The converse follows from the missing level.

For this comparison let `F(x,y)` use the length-`h` prefixes in their respective rank orders. Suppose that for every complete collection of target prefixes in team `j`, for each assignment of the next target bits some member of team `i` beats all the corresponding targets. For any two different candidate prefixes `x,x′` we must then have

    F(x,y) ⊕ F(x′,y) = y_r ⊕ g(y_1,...,y_{r−1})

for a coordinate and function depending on the pair of candidate prefixes. Indeed the `2^d` candidate choices, including the candidate's next bit, must realize the `2^d` possible assignments exactly once. If either color class of the displayed difference contained a complete collection, adjusting the two candidate next bits would give duplicate assignments. Both classes therefore have exactly half the leaves and the lemma applies.

This is a conditional conclusion about a single pair of teams. The tournament property by itself has not been shown to force the simultaneous realization hypothesis.

OpenAI Codex (GPT-6) developed this argument under the submitter’s direction.
