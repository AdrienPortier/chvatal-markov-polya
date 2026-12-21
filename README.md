# Chvátal's Problem for the Markov–Pólya Distribution: Hypergeometric and Beta-Binomial Cases

**Adrien Portier** (`portier.adrien@outlook.com`)

[![Paper PDF](https://img.shields.io/badge/Paper-PDF-b31b1b.svg)](paper/main.pdf)
[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25458191.svg)](https://doi.org/10.5281/zenodo.25458191)
[![License: Apache-2.0](https://img.shields.io/badge/License-Apache--2.0-blue.svg)](LICENSE)

Companion repository for the paper [*Chvátal's Problem for the Markov–Pólya Distribution: Hypergeometric and Beta-Binomial Cases*](paper/main.pdf). It contains the LaTeX manuscript, the exact computer-assisted certificates in plain-text format, their generators, independent checkers, and cross-checks.

---

## Main Result (Theorem 1.2)

Let $X_m \sim \mathrm{MP}(N, K, n, c)$ be a Markov–Pólya random variable with integer admissible mean $m = nK/N$, reinforcement ratio $\rho = nc/N$, admissible step $h$ ($h = a = n/\gcd(N,n)$ if $c = -1$, and $h = 1$ if $c \ge 0$), and target $m_\rho = n(2+\rho)/3$.

| Regime | Law of $X_m$ | Minimizer $m^\star$ of $m \mapsto P(X_m \le m)$ | Proof |
| :--- | :--- | :--- | :--- |
| $c = -1$, $N = 2n$ ($\rho = -\frac{1}{2}$) | $\mathcal{H}(2n, K, n)$ | $n/2$ ($n$ even); $(n-1)/2$ and $(n+1)/2$ ($n$ odd) | Analytic, by hand (Theorem 2.3) |
| $c = -1$, $2n \le N$ ($-\frac{1}{2} \le \rho < 0$) | $\mathcal{H}(N, K, n)$ | Strictly unimodal; $\|m^\star - m_\rho\| < a$, unique if $m_\rho$ admissible | Unimodality by hand; exact Bernstein certificates (Sec. 6, App. A) |
| $c = 0$ ($\rho = 0$) | $\mathrm{Bin}(n, m/n)$ | $\lfloor 2n/3 + \frac{1}{2} \rfloor$ (unique) | Literature (Janson; Barabesi–Pratelli–Rigo; Sun) |
| $c > 0$, $0 < \rho < 1$ | $\mathrm{BB}(n; m/\rho, (n-m)/\rho)$ | Strictly unimodal; $\|m^\star - m_\rho\| < 1$, unique if $m_\rho \in \mathbb{Z}$ | Unimodality by hand; exact interval certificate (Sec. 7) |
| $c > 0$, $\rho \ge 1$ | $\mathrm{BB}(n; m/\rho, (n-m)/\rho)$ | $n - 1$ (unique, $n \ge 2$) | Analytic, by hand (Theorem 4.5) |

![Overview of the Markov–Pólya family across all reinforcement regimes](assets/markov_polya_overview.png)

> Left: exact unimodal profiles $m \mapsto P(X_m \le m)$ for $n = 30$ in each branch (including the degenerate endpoints $m = 0, n$, where $P = 1$), with circled minimizers moving from $n/2$ ($N=2n$) through $2n/3$ (binomial) to $n - 1$ ($\rho \ge 1$). Right: minimizer proportion $m^\star/n$ as a function of $\rho = nc/N$, lying in the localization band $(m_\rho \pm 1)/n$ for $\rho < 1$ and equal to $(n-1)/n$ for $\rho \ge 1$.

---

## Proof Architecture

All regimes are treated within a common beta-binomial representation and one cell identity $\Delta_k = D_k^{(\alpha)}(1 - J_k^{(\alpha)})$. Strict unimodality is proved analytically for every parameter value; localization then reduces to checking two signs outside the candidate interval, certified for all sample sizes $n$ by compactification in $1/n$ (or $1/k, 1/k'$) using exact rational and outward-rounded dyadic arithmetic (without floating-point conclusions).

![Logical structure of the proofs](assets/proof_structure.png)

---

## Illustrative Figures by Branch

### Hypergeometric Branch ($c = -1$, $2n \le N$)

![Exact hypergeometric minimizers and which neighbour of the target wins](assets/fig_location.png)

> (a) Exact minimizers $K^\star/N$ for all $N \le 200$ with $\gcd(N,n) \ge 2$, colored by $n$: the horizontal bands far from the line $(2-n/N)/3$ all come from small $n$. (b) For $n \mid N$, the minimizer is one of the two integers next to $\kappa$; blue when it is $\lfloor\kappa\rfloor$, orange when it is $\lceil\kappa\rceil$. The dashed curve is the second-order prediction of Remark 5.2 (heuristic, not used in the proofs).

![How the cell criterion locates the minimizer, hypergeometric case](assets/fig_crossing.png)

> How to read the proof, for $n = 10, 100, 1000$ ($N = 3n$). Top: $P(X_k \le k)$ at the integer means $k$; each arrow is one step, blue when the probability goes down, orange when it goes up. The target $\kappa = 5n/9$ is usually not an integer, so the minimizer (circle) is an integer next to it. Bottom: each step as one bar, positive exactly when the arrow goes down ($J_k > 1$, Lemma 3.3). The theorem: the bars change sign once, inside the window $(\kappa-1, \kappa+1)$ (yellow), for every $n$.

### Beta-Binomial Branch ($c > 0$, $0 < \rho < 1$)

![Exact beta-binomial minimizers and deviation map](assets/fig_bb_location.png)

> (a) Exact minimizers $m^\star/n$ for $3 \le n \le 100$, colored by $n$. (b) Deviation $m^\star - n(2+\rho)/3$ over the whole $(\rho, n)$ plane: it always stays in $(-1, 1)$, as stated in Theorem 1.2; the dark corner near $\rho \to 1^-$ is where $m^\star = n-1$ while $m_\rho \to n$.

![How the cell criterion locates the minimizer, beta-binomial case](assets/fig_bb_crossing.png)

> Same reading for the beta-binomial law with $\rho = 1/2$ and target $\tilde\kappa = 5n/6$: the steps go down then up, and the change of sign always falls inside the window $(\tilde\kappa - 1, \tilde\kappa + 1)$.

#### Qualitative Behavior and Phase Transition

![Distinctive features across all regimes](assets/fig_particularities.png)

> (a) Interpolating family $Q_k^{(n,\theta)}$, $\theta$ from $10^{-6}$ to $10^{4}$ on a log scale, $n = 30, 160, 1000$: $k^\star/n$ follows $\kappa/n = \frac{1+2\theta}{3(1+\theta)}$ on the proved domain $\theta \ge 1$ (green), tends to the binomial value $2/3$ as $\theta \to \infty$ and to $1/e$ as $\theta \to 0^+$ (Open Question 3 concerns $\theta < 1$). (b) Beta-binomial, $20 \le n \le 100$: which neighbour of $m_\rho$ is the minimizer, as a function of the fractional part $`\{m_\rho\}`$; the dashed curve $\frac{1}{2} + \frac{1+2\rho}{15(1+\rho)}$ is an asymptotic heuristic. (c) $\min_m P(X_m \le m)$ for $n = 10, 30, 100, 10000$: it tends to $1/2$ for $\rho \le 1$ and to $1 - (1+\rho)^{-1/\rho}$ for $\rho \ge 1$, with a corner at $\rho = 1$.

---

## Certificates and Verification

Each computer-assisted step is stored as a compressed plain-text JSON Lines certificate (`verification/certificates/*.jsonl.gz`) containing exact rational or dyadic integer records, verified independently of the program that produced it.

| Certificate | Statement | Size / Statistics | Independent cross-check |
| :--- | :--- | :--- | :--- |
| `small_n` | Theorem A.1 ($c=-1$, $3 \le n \le 200$, all $\theta \ge 1$) | 7,091 Bernstein intervals | Root isolation in FLINT/Arb |
| `large_n_left`, `large_n_right` | Proposition 6.6 ($c=-1$, $n \ge 201$, all $\theta \ge 1$) | 49,850 and 137,812 rational terms; 102,960 and 294,000 positive Bernstein coeffs | Independent PARI/GP re-implementation |
| `beta_binomial` | Lemma 7.1 ($c>0$, $0 < \rho < 1$, all $n \ge 3$) | 19,609 boxes across 1,608 cases (max bisection depth 15, 149 s) | C++ 128-bit verifier + two alternative domain splits |

### Reproducing the Verification

```sh
cd verification
pip install -r requirements.txt          # python-flint, sympy
python3 verify_all.py                    # verify all certificates in exact arithmetic
python3 verify_all.py --regenerate       # optionally rebuild all certificates from scratch
```

See [verification/README.md](verification/README.md) for full details on the certificate format and cross-checks.

---

## Repository Structure

| Path | Description |
| :--- | :--- |
| [paper/](paper) | Manuscript source `main.tex`, compiled `main.pdf`, and figures (`figures/fig_overview.pdf`, `figures/proof_structure.tex`, `figures/make_figures.py`). |
| [verification/](verification) | Plain-text JSONL certificates, generators, exact-arithmetic checkers (`verify_all.py`), `large_n` derivation, and independent cross-checks. |
| [assets/](assets) | Rendered diagrams and illustrative plots used in this README. |

### Building the Manuscript

```sh
cd paper
latexmk -pdf main.tex
```

---

## Archive & License

- **Preprint:** Submitted to HAL (pending moderation; permanent identifier to be added upon approval).
- **Code & certificates archive:** [doi:10.5281/zenodo.25458191](https://doi.org/10.5281/zenodo.25458191) (Zenodo).
- **License:** [Apache License 2.0](LICENSE).
