# Conditional variance in Schütte’s tournament problem

Tony Montero Canete · 26 December 2026 · **Partial result for [Erdős problem 902](https://erdosproblemaday.com/problem/902)**

[Read the six-page proof](output/pdf/paper.pdf) · [LaTeX source](paper.tex) · [Exact certificate](certify.py) · [Research log in Spanish](RESEARCH.md)

Let $f(n)$ be the minimum number of vertices in a tournament on at least $n$ vertices in which every set of $n$ players has a common opponent who beat them all. The main result is

$$
\liminf_{n\to\infty}\frac{f(n)}{n2^n}\ge\frac{7723}{10000}=0.7723.
$$

The result also holds for the geometric mean of the two side sizes in the bipartite problem, assuming each side has at least $n$ vertices and both satisfy the common predecessor condition. The order of growth remains open. The classical upper bound is $(\ln 2+o(1))n^2 2^n$.

## What changes

[Mukunda](https://github.com/Vittal-Mukunda/erdos-902-schutte/tree/schutte-paper-v1) counts common predecessors at successive levels. [Patel](https://gist.github.com/Kapersky1337/5dc6b7804f0a0fcea5db54c5724e9e57) compares two successive choices and obtains 0.771523046875. [Svyable](https://github.com/Svyable/erdos-902/tree/faf656a136a076266eef5b5ef45aeb813196f991) reports an effective 0.77153268 for ordinary tournaments. The present bound is asymptotic.

Section 3 compares one random trace with the intersection of two conditionally independent copies. The same overlap enters both estimates. Keeping its slack bounds the conditional variance outside the first trace and improves the lower bound. Section 5 gives an explicit sequence satisfying the scalar inequalities at all levels. Its limiting coefficient 0.775 is a limitation of that system alone. It gives no upper bound for tournaments.

## Reproduce the calculations

Use Python 3.10 or later with only the standard library. Run each script from this directory. The Make targets also compare the saved outputs.

| Command | Role | Expected output |
| --- | --- | --- |
| `python3 certify.py` | Exact rational enclosures for Sections 4 and 5, including 1,322 retained intervals | [checks.txt](checks.txt) |
| `python3 crosscheck.py` | Separate 65-digit numerical check with adaptive subdivision and a failing control at 5.70 | [audit.txt](audit.txt) |
| `python3 paley.py` | Finite checks of the overlap identities and entropy estimates on two Paley tournaments | [paley.txt](paley.txt) |

Only the first script enters the proof. It bounds logarithms by rational series and square roots by integer square roots. The second uses a different entropy formula. The third uses exact fractions for the counts and floating point for the entropy tests. The finite examples do not establish an asymptotic estimate.

Use `make check audit examples` for all three comparisons. Use `make paper` with pdfLaTeX and the packages listed in the source to rebuild the PDF, or `make all` for both tasks.

## Authorship and review

OpenAI Codex (GPT-6) developed and wrote the proof, code and documentation under the submitter’s direction. Separate Codex agents reviewed the arguments and calculations. No independent human verification or Lean formalization of this proof is claimed.
