# A finite transversal number for the Paley tournament on 67 players

Tony Montero Canete · 28 December 2026 · [Erdős problem 902](https://erdosproblemaday.com/problem/902)

Write $P(v)$ for the predecessors of $v$, where $u$ beats $v$ if
$v-u$ is a nonzero square mod 67. A set $H$ is a transversal if
$H\cap P(v)\cap P(w)\ne\varnothing$ whenever $v\ne w$. The minimum
size of such an $H$ is **15**. The lower bound is computer-assisted.

## Upper bound

The 15 players

    3 8 12 13 28 31 32 42 43 44 46 50 51 53 58

hit all 2,211 pairs. This set is obtained from the 16 players of
$P(0)\cap P(1)$ by dropping 45 and 52 and inserting 50. The file
`audit.py` checks the witness from `exchange.txt` directly
using Euler's criterion. It also checks all recorded local optima by
tabulating which outside sets remain feasible after deleting each subset
of the original rows. This independent method intersects bit sets over
the subset lattice. All histograms and witnesses agree with the logs.

## Lower bound

It suffices by monotonicity to exclude a transversal of size 14.
Write $d_v=|H\cap P(v)|$. For any target $v$, the out-neighborhoods
of $H\cap P(v)$ cover all 67 vertices, by the pair condition and the
fact that they beat $v$ itself. Translations and multiplication by
nonzero squares preserve the tournament. Thus one may move $v$ to 0
and any prescribed predecessor to -1.

* **Some degree at most 5.** The program `tau67.cpp` enumerates all
  subsets of $P(0)$ containing -1 and of size at most 5 whose out-neighborhoods
  cover every vertex. There are none of sizes 1 through 4 and 3,335 of
  size 5. Among scalar multiples containing -1, retain the least binary
  mask. This gives 667 representatives. The multipliers to test are
  exactly $-1/i$ for the five members $i$ of each set. For each
  representative $D$, the other nine members must be outside $P(0)$.
  Each pair still unhit by $D$ gives the constraint
  $(P(v)\cap P(w))\setminus P(0)$. Branch on the first unhit
  constraint, choosing one of its available members and forbidding all
  earlier options for that constraint. Every feasible completion belongs
  to the branch of its earliest chosen member. Remove satisfied constraints
  and stop when an unhit constraint has no available member. With budget
  one, take the intersection of all remaining constraints. None of the
  667 cases has a completion.
* **All degrees at least 6.** Each player beats 33 vertices and any two
  players beat 16 common vertices, verified in `tau67.cpp`. Consequently
  $\sum_v d_v=462$ and $\sum_v d_v^2=462+14\cdot13\cdot16=3374$.
  The nonnegative integers $e_v=d_v-6$ satisfy $\sum e_v=60$ and
  $\sum e_v^2=242>4\sum e_v$, so some degree is at least 11.
  Normalize that target to 0 and one selected predecessor to -1.
  The program `high67.cpp` enumerates 11-subsets of $P(0)$ containing
  -1, followed by three arbitrary distinct additional players in increasing
  order. At a stage with $s$ players chosen every target must already
  have at least $s-8$ wins against it. A target with equality must
  be beaten by every further player. These two rules prune the search.
  Exactly 16,107,983 initial 11-subsets have every degree at least 3.
  None can reach degree 6 at every target after three more players.

The two cases exhaust all possibilities. This is a result for the fixed
Paley tournament and does not determine the minimum for other tournaments.

## Local exchanges

The script `forced.py` anchors one target at zero by translation and
checks the entire $S_4$ condition in the four Paley tournaments below.
For each anchored pair it finds all players who are the unique option
for some completion to two pairs, and the minimum number that can be
retained if no substitutions are allowed. The additional test at order
103 fails $S_4$. The pair of targets 0 and 1 together with 46 and 56
has no common predecessor at that order.

For $R=P(0)\cap P(1)$ and each $X$ of size $b$ outside $R$, the script
`exchange.py` minimizes the size of $H$ with $H\setminus R=X$.
After discarding requirements met by $X$, intersect each remaining
requirement with $R$ and discard redundant supersets. Every singleton
must be selected. If none remain, branch on a smallest unmet requirement
until every pair is covered. The table gives the smallest total over
all choices of $X$ of the stated size, counting $X$ itself.

| Order | Size of $R$ | Forced if $b=0$ | $b=0$ | $b=1$ | $b=2$ |
|---:|---:|---:|---:|---:|---:|
| 67 | 16 | 16 | 16 | 15 | 15 |
| 71 | 17 | 17 | 17 | 16 | 15 |
| 79 | 19 | 13 | 17 | 16 | 16 |
| 83 | 20 | 9 | 17 | 16 | 16 |

Only the order 67 has a global optimality proof here.

## Reproduction

Use Python 3.10+ and a C++17 compiler supporting unsigned 128-bit integers.
Run `make paley67` at the repository root, or run the commands below
in this directory with assertions enabled.

```sh
python3 -B forced.py | diff -u forced.txt -
python3 -B exchange.py | diff -u exchange.txt -
python3 -B audit.py | diff -u audit.txt -
clang++ -O3 -std=c++17 tau67.cpp -o tau67
clang++ -O3 -std=c++17 high67.cpp -o high67
./tau67 | diff -u tau67.txt -
./high67 | diff -u high67.txt -
```

With this Mac's Command Line Tools, add
`-isystem /Library/Developer/CommandLineTools/SDKs/MacOSX.sdk/usr/include/c++/v1`
to each compile command. CPU times here were about 2, 59 and 2 seconds,
respectively, for the Python audit and the two searches. Progress messages
from `tau67` use standard error.

OpenAI Codex (GPT-6) developed and drafted this argument under the submitter's direction.
