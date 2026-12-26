# Coupling successive witnesses in Schütte’s tournament problem

Tony Montero Canete · 26 December 2026 · **Partial result for [Erdős problem 902](https://erdosproblemaday.com/problem/902)**

[Read the new paper](output/pdf/cascade.pdf) · [LaTeX source](cascade.tex) · [Channel certificate](channel.py) · [Joint certificate](cascade.py) · [Research log in Spanish](RESEARCH.md)

Let $f(n)$ be the minimum order of a tournament on at least $n$ vertices in which every $n$-set has a common predecessor. The new lower bound is

$$
\liminf_{n\to\infty}\frac{f(n)}{n2^n}\ge \frac{7755}{10000}=0.7755.
$$

It applies also to the geometric mean of the two side sizes of a bipartite tournament with the property on both sides. The order of growth remains open. The classical upper bound is $(\ln 2+o(1))n^2 2^n$.

## How the second paper passes 0.775

The [earlier paper](output/pdf/paper.pdf) showed that a particular list of scalar inequalities admits a profile approaching 0.775. The second paper changes the joint law of two random choices. A noisy observation of the second witness lets the first sample gain conditional overlap at a controlled information cost. Three copies drawn given the observation and the first witness test how much variance remains. A separate independent observation handles dependence between the predicted sample bit and the posterior. Adjacent steps share one entropy inequality.

Section 7 explains a remaining obstacle. The new scalar constraints admit a profile tending to 1. Random arrays also realize those limiting sizes on typical paths while leaving arbitrary intersections uncontrolled. Neither construction is an upper bound on $f(n)$.

## Verify the second paper

Run these commands from this directory with Python 3.10 or later. No third-party Python packages are needed.

| Command | Role | Saved output |
| --- | --- | --- |
| `python3 channel.py` | Checks the binary coupling lemma on the entire unit square by rational subdivision | [channel.txt](channel.txt) |
| `python3 cascade.py` | Uses [certify.py](certify.py) for logarithms. Checks the information bound for the signal, the six pairs of inequalities and the three positive linear combinations | [cascade.txt](cascade.txt) |
| `python3 diagnostics.py` | Demonstrates the dependence issue on two bits exactly and compares the profile identities numerically at eleven depths | [diagnostics.txt](diagnostics.txt) |

The first two programs certify the proof. The third is a separate experiment. An [independent rational implementation](independent902.py) reads only the two literal tables and enumerates all information and size endpoints jointly. Run it with `python3 independent902.py` and compare the [output](independent902.txt). `make signals` also compares all four outputs. Use `make signals-pdf` to rebuild the new PDF with pdfLaTeX.

## First paper · Conditional variance in Schütte’s tournament problem

[Original revision](https://github.com/mocca95/erdos-902-variance/tree/e981df3d2124fae925000fdedd186a403d7e904b) · [Public verdict Z9WFBP](https://erdosproblemaday.com/submission/z9wfbp)

[Read the six-page proof](output/pdf/paper.pdf) · [LaTeX source](paper.tex) · [Exact certificate](certify.py) · [Research log in Spanish](RESEARCH.md)

Let $f(n)$ be the minimum number of vertices in a tournament on at least $n$ vertices in which every set of $n$ players has a common opponent who beat them all. The first bound was

$$
\liminf_{n\to\infty}\frac{f(n)}{n2^n}\ge\frac{7723}{10000}=0.7723.
$$

The result also holds for the geometric mean of the two side sizes in the bipartite problem, assuming each side has at least $n$ vertices and both satisfy the common predecessor condition. The order of growth remains open. The classical upper bound is $(\ln 2+o(1))n^2 2^n$.

### Previous method

[Mukunda](https://github.com/Vittal-Mukunda/erdos-902-schutte/tree/schutte-paper-v1) counts common predecessors at successive levels. [Patel](https://gist.github.com/Kapersky1337/5dc6b7804f0a0fcea5db54c5724e9e57) compares two successive choices and obtains 0.771523046875. [Svyable](https://github.com/Svyable/erdos-902/tree/faf656a136a076266eef5b5ef45aeb813196f991) reports an effective 0.77153268 for ordinary tournaments. The present bound is asymptotic.

Section 3 compares one random trace with the intersection of two conditionally independent copies. The same overlap enters both estimates. Keeping its slack bounds the conditional variance outside the first trace and improves the lower bound. Section 5 gives an explicit sequence satisfying the scalar inequalities at all levels. Its limiting coefficient 0.775 is a limitation of that system alone. It gives no upper bound for tournaments.

### Reproduce the earlier calculations

Use Python 3.10 or later with only the standard library. Run each script from this directory. The Make targets also compare the saved outputs.

| Command | Role | Expected output |
| --- | --- | --- |
| `python3 certify.py` | Exact rational enclosures for Sections 4 and 5, including 1,322 retained intervals | [checks.txt](checks.txt) |
| `python3 crosscheck.py` | Separate 65-digit numerical check with adaptive subdivision and a failing control at 5.70 | [audit.txt](audit.txt) |
| `python3 paley.py` | Finite checks of the overlap identities and entropy estimates on two Paley tournaments | [paley.txt](paley.txt) |

Only the first script enters the proof. It bounds logarithms by rational series and square roots by integer square roots. The second uses a different entropy formula. The third uses exact fractions for the counts and floating point for the entropy tests. The finite examples do not establish an asymptotic estimate.

Use `make check audit examples` for all three comparisons. Use `make paper` with pdfLaTeX and the packages listed in the source to rebuild the PDF, or `make all` to run both papers’ checks and rebuild the PDFs.

## Authorship and review

OpenAI Codex (GPT-6) developed and wrote the proof, code and documentation under the submitter’s direction. Separate Codex agents reviewed the arguments and calculations. No independent human verification or Lean formalization of this proof is claimed.
