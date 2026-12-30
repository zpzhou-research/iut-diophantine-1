# iut-diophantine-1

Computational supplement to Zhong-Peng Zhou, *Inter-universal Teichmüller theory and explicit Diophantine results over the rational numbers. I*.

This copy accompanies the v3 revision of the manuscript [arXiv:2503.14510](https://arxiv.org/abs/2503.14510). Theorem 3.2 has constants 6 and 12, and Corollary 3.3 has constant 169.

To check one result, open its notebook for a worked example or run the command in the same row. Both use the same verification code. The notebook names follow the numbering in the paper.

| Paper | Recompute from the repository root | What to check |
|---|---|---|
| [Proposition 2.7 and Remark 2.7.1](2.7_local_volumes.ipynb) | `python run.py local_volumes` | Both ramification datasets for every auxiliary prime from 11 to 113 |
| [Lemma 2.8](2.8_prime_sums.ipynb) | `python run.py prime_sums` | The prime-sum inequality for 600,000 through 10,000,000 |
| [Theorem 3.2](3.2_interval_cover.ipynb) | `python run.py abc_cover` | Two inequalities at both endpoints of each of 135 intervals |
| [Theorem 4.2](4.2_height_bounds.ipynb) | `python run.py heights` | The eight bounds in Table 1 from the weights in Table 2 |
| [Corollary 4.4](4.4_fermat_search.ipynb) | `python run.py fermat_search` | All 250 search bands for exponents at least 9 |

## Run the checks

Use Python 3.9 or later with assertions enabled. The command line uses only the Python standard library. To run a notebook, select a Python 3 kernel in Jupyter and execute its cells in order.

The local volumes, interval cover and height bounds require only Python. The two other checks compile C++17 in a temporary directory. Use a compiler with 128-bit integer support for the prime sums, and install GMP with C++ bindings for the Fermat search. The default compiler is `g++`. Set `CXX` to select another compiler.

On Debian or Ubuntu, including Ubuntu under WSL on Windows, the required packages are `python3`, `g++` and `libgmp-dev`. Use `python3` in the commands below if needed.

For quick checks of rounding, ramification, interval coverage and distinct powers, run

```sh
python -m unittest discover -s tests -v
```

To see how the search works, run [the Corollary 4.4 notebook](4.4_fermat_search.ipynb) up to **Full search**. The example tests all 24,420 admissible pairs in band 89 and shows how many remain after each test. It uses only Python. The full search also requires the C++ compiler and GMP.

To reproduce every calculation, allow several minutes and run

```sh
python run.py all
```

Expect six `PASS` lines. [run.py](run.py) checks the freshly computed text against the five JSON files and one TSV file in [results/](results/). It stops on a failed mathematical check or reports the first line that differs. It never writes to the reference files.

### Running the full search

Allow several minutes. By default the search uses the available logical CPUs, up to 24. To use eight workers, run

```sh
python run.py fermat_search --jobs 8
```

The same option works with `all`. In the notebook set `jobs = 8` in the **Full search** cell.

The notebook and terminal update about once a second. Redirected logs update about every 15 seconds. The first few seconds are used to measure speed. The percentage estimates the work done. The time left also depends on how that work is divided among workers. Each band runs on a single worker. If only one band is still running, other workers cannot help finish it.

**How to read the estimate.** Band 175 has over five billion admissible pairs. Band 258 has none, yet it takes time to enumerate its 39 million possible sums $c$. The [time estimate](src/search_progress.py) uses both counts. It measures the cost of enumerating sums and the additional cost of testing pairs during the current run. Changes in machine load can affect the estimate.

For the display, [bands.tsv](results/bands.tsv) supplies the expected counts in each band. Each worker computes its own counts from scratch. The search bounds, tests and stopping conditions are independent of the estimates. The display reaches 100% only after all 250 bands have been checked and both output files match.

## Reading the calculation

### Product height (Theorem 3.2)

Start at [verify()](src/interval_bounds.py) or work through the first three intervals in [the notebook](3.2_interval_cover.ipynb). The paper treats $H\le180$ and $H\ge3\cdot10^{13}$ analytically. For each intervening interval $[L,U]$, the program checks (3.1) at $U$ and uses Lemma 3.1 to bound $H-3\log\operatorname{rad}(abc)$ by the affine function $Y(H)$ in (3.2). Both target functions are concave, so checking the two endpoints suffices.

1. [The local calculation](src/local_intervals.py) uses the primes from 17 to 89 on both $[180,500]$ and $[500,1000]$. For each prime $p$, fix whether $p$ divides $N$. Maximize over the admissible ramification indices for each auxiliary prime, then sum before comparing the two cases. In (3.3), increasing the coefficient of $r$ by $d$ allows us to subtract $d$ once in the case $p\mid N$. The two intervals use $d=30$ and $d=10$, respectively.
2. [The remaining 133 intervals](src/averaged_intervals.py) start at $L=1000$ and end at $U=\min(\lceil6L/5\rceil,3\cdot10^{13})$ at each step. For $\sqrt L/2<\ell\le\sqrt{L\log L}$, sum the bounds from Proposition 2.7. The volume bounds come from (1.17) below 401, from $f_2(\ell)$ up to 199999 and from $1.51\ell$ thereafter. Each bound is rounded up to tenths.
3. [The endpoint calculation](src/interval_math.py) encloses logarithms at scale $10^{10}$. After removing a power of two, 14 terms of the series for twice the inverse hyperbolic tangent lose less than 14 scaled units to rounding and less than one to the omitted tail. Integer square roots and $1.732050 < \sqrt{3}$ give upper bounds in millionths.

In [abc_cover.json](results/abc_cover.json), divide `A_upper_scaled` and `C_upper_scaled` by $10^{10}$ to get the upper bounds used in the hypothesis of Lemma 3.1. The two pairs in `endpoints` give bounds in millionths, first at $L$ and then at $U$. At a shared endpoint both adjoining lines are checked. The largest bounds are

| Range | $Y(x)/\sqrt{x\log x}$ | $\max(0,Y(x)/\sqrt{x}-\sqrt{3\log x})$ |
|---|---:|---:|
| Local | 5.926226 | 11.023389 |
| Averaged | 5.934241 | 11.441531 |
| Required strict threshold | 6 | 12 |

Corollary 3.3 with constant 169 follows analytically from the second inequality.

### Local volumes, prime sums and height bounds

- [The volume calculation](src/local_volumes.py) gives the admissible indices and the coefficients of Corollary 1.13. The local intervals use these same indices and parameters. [The interval code](src/rational_bounds.py) brackets π by adjacent partial sums in Machin's formula. It encloses logarithms using 48 significant decimal digits and rounds the input and output outwards.
- [The prime-sum calculation](src/prime_sums.cpp) uses a denominator of $2^{40}$. On every block the upper bound for the sum at the right endpoint must be smaller than the lower bound for the target at the left endpoint.
- [The height calculation](src/height_bounds.py) follows the printed row order. In [heights.json](results/heights.json), `q` is $1/M$ and `gap` is the maximum deficit at the indicated prime. The last row checks the upper endpoint against the exact rational threshold 363.722 before formatting it as 363.721612278767.

### Perfect powers (Corollary 4.4)

For a short example, start with band 89 in the [notebook](4.4_fermat_search.ipynb). For the full calculation, read the following functions in [fermat_search.cpp](src/fermat_search.cpp) in order.

1. `band` splits the range of $c$ into smaller intervals. `search_tile` includes the possible summands $b$ below each interval.
2. `SummandWindow::advance` finds the admissible $b$ for the current $c$. `check_pairs` tests parity and the two residues of $c-b$.
3. `check_difference` uses exact integer roots to decide whether $c-b$ is a power of exponent at least 9. It then computes $\gcd(b,c)$.

[The Python verifier](src/fermat_search.py) compares a small search with direct enumeration. In the full search it checks coverage, counts the distinct sums in each band independently and verifies each reported equality. [The band table](results/bands.tsv) records the counts after every test. [The summary](results/fermat_search.json) lists 16 exact equalities after filtering. All 16 have a common factor.

[MIT License](LICENSE)
