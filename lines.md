# An obstruction to using homogeneous binary equations

Tony Montero Canete · 27 December 2026 · [Erdős problem 902](https://erdosproblemaday.com/problem/902)

A tournament of order $M\ge n$ has $S_n$ if every $n$ players have a common predecessor. Write $f(n)$ for the least order with this property. Suppose $n\ge4$ and the tournament has $S_n$. Label any group $A$ of $R=2^m-1$ players by the nonzero vectors of $\mathbb F_2^m$, with $m\ge2$.

The reason to try homogeneous equations is that when $m=n+1$ any $n$ linear forms vanish simultaneously on some label. Thus, if for each outside player $y$ the labels beating it are exactly the nonzero solutions of $l_y(x)=0$, then every $n$ outside players admit a common predecessor in $A$. We show what the opposite direction costs, without assuming any rules within $A$ or outside it.

**Proposition.** Choose any linear form $l_y$ for each outside player $y$, allowing zero forms. Write $E_y$ for the number of labels $x$ for which $l_y(x)=0$ but $y$ beats $x$. Then
$$
 \sum_{y\notin A} E_y\ \ge\
 \frac{R-1}{2}\big(f(n-3)-(R-2)/3\big).                           \tag{1}
$$
In particular for $m=n+1$, even with arbitrary internal games the exact rule is impossible for all sufficiently large $n$. If $M=O(n2^n)$, a positive fraction of the cross games must violate the rule in this one direction.

**Proof.** Call a triple $x,z,x+z$ a line, where $x,z$ are distinct nonzero labels. There are $R(R-1)/6$ lines. Each has at least $f(n-3)$ common predecessors, since its predecessors induce a tournament with $S_{n-3}$ by appending targets within that set. If there were fewer than $n-3$ predecessors we could append them all, then pad. On average at most $(R-2)/3$ of these predecessors are internal. Indeed a player with $a$ wins inside $A$ beats at most $\binom a2/3$ lines, by counting pairs. Summing $\binom a2$ over players in $A$ counts the transitive triples inside $A$ and gives at most $\binom R3$. Divide by three times the number of lines.

Fix an outside player and write $l=l_y$, $E=E_y$. If $l$ is zero, the player beats at most $E(E-1)/6$ whole lines. If $l$ is nonzero, a line either lies in its kernel or has exactly one point there. The former type contributes at most $E(E-1)/6$ by counting pairs. For each of the $E$ points beaten in the kernel, there are $2^{m-2}$ lines of the latter type through it, by pairing the points where $l=1$ by translation. The total is at most
$$
 E\left(\frac{2^{m-1}-2}{6}+2^{m-2}\right)=ER/3 .
$$
The same upper bound works for the zero form. Summing proves (1). For $m=n+1$, use $f(k)\ge(k+1)2^{k-1}$, since any $k-1$ targets have at least $k+1$ predecessors (otherwise pad the nonempty set of common predecessors to size $k$ and append a player beating that padded set, who must be distinct from all earlier targets), and greedy halving gives the remaining factor.

The bound of $ER/3$ on lines at an outside player is attained by a player beating the entire group and a nonzero form. No simultaneous sharpness for the tournament is claimed. The [finite check](lines.py) covers every win pattern at dimensions two to four, for the zero form and a representative nonzero form. All nonzero forms are equivalent by a linear change of basis. In [the output](lines.txt), tight counts equality in the bound of $ER/3$ with $E>0$.

**Minimum orders.** For infinitely many $n$ every minimum tournament with a group of size $R=2^{n+1}-1$ as above has at least a fraction $1/16-o(1)$ of the cross games violating the rule in the specified direction. Indeed take successive record lows of $f(n)/(n^3 2^n)$ as in [the mixed orientation note](reverse.md). They exist because the classical probabilistic bound is $O(n^2 2^n)$. Then $f(n-3)/f(n)\ge (1-3/n)^3/8$, and $R=o(M)$. Divide (1) by $R(M-R)$.

The $1/16-o(1)$ bound even holds on a set of indices of natural density one. Put $b_n=\ln(f(n)/2^n)$. This sequence is nondecreasing by $f(n)\ge 2f(n-1)+1$ (average the indegrees), and $b_n=O(\ln n)$. The sum of $b_n-b_{n-3}$ from $4$ to $N$ is $O(\ln N)$ by telescoping. Thus at most $O((\ln N)^2)$ of those indices have $b_n-b_{n-3}>1/\ln n$. At all remaining indices $f(n-3)/f(n)\ge e^{-1/\ln n}/8$, as required.

## Allowing the subspace to change after each target

Consider a different proposed sufficient condition for $S_n$. Start with the nonzero points of $\mathbb F_2^m$ as available players. After each of $n$ successive targets one may keep any nonzero-dimensional linear subspace of the previous space whose nonzero points all beat the new target. The choices may depend on all earlier targets. Suppose this can always be done, even when each next target can depend on the space kept. Then
$$
 m\ge 1+n\lfloor\log_2(n+1)\rfloor .
$$
Indeed, in a space of dimension $d$ take all the nonzero points of a subspace of dimension $\min(d,\lfloor\log_2(n+1)\rfloor)$. These at most $n$ players have a common predecessor. Choose that player as the next target. It is distinct from the earlier targets since they lose to all currently available players. Any retained subspace must have zero intersection with the one just used. The dimension therefore drops by at least $\lfloor\log_2(n+1)\rfloor$ at every successful step. This argument needs the specified subspace condition. In an arbitrary tournament one can keep all the remaining players, who need not form a subspace.

OpenAI Codex (GPT-6) developed and drafted this proof under the submitter's direction.
