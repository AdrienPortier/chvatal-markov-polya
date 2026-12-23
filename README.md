# Chvátal's Problem for the Markov–Pólya Distribution: Hypergeometric and Beta-Binomial Cases

**Adrien Portier**

[![Paper PDF](https://img.shields.io/badge/Paper-PDF-b31b1b.svg)](paper/chvatal-markov-polya.pdf)
[![alphaXiv](https://img.shields.io/badge/alphaXiv-10.83249%2Fjv5s--6s42-9a2036.svg)](https://www.alphaxiv.org/abs/2612.chvatal-markov-polya-distribution)
[![Certificate archive](https://zenodo.org/badge/DOI/10.5281/zenodo.25458191.svg)](https://doi.org/10.5281/zenodo.25458191)
[![License: Apache-2.0](https://img.shields.io/badge/License-Apache--2.0-blue.svg)](LICENSE)

The [manuscript](paper/chvatal-markov-polya.pdf) studies which admissible integer mean $m$ minimizes $P(X_m\le m)$ in the Markov–Pólya family. The preprint is available on [alphaXiv](https://www.alphaxiv.org/abs/2612.chvatal-markov-polya-distribution) (DOI [10.83249/jv5s-6s42](https://doi.org/10.83249/jv5s-6s42)). This repository contains the [LaTeX source](paper/chvatal-markov-polya.tex), exact certificates, generators and checkers.

## Localization

Write $\rho=nc/N$, let $m_\rho=n(2+\rho)/3$, and set $a=n/\gcd(N,n)$ in the hypergeometric case. Theorem 1.2 gives unimodality for the hypergeometric and beta-binomial branches. When the target in a localization bound is admissible, it is the unique minimizer.

| Regime | Minimizer | Proof |
| :--- | :--- | :--- |
| Hypergeometric, $c=-1$, $2n\le N$, $n\ge3$ | $\lvert m^\star-m_\rho\rvert<a$. At $N=2n$, the minimizers are the nearest integers to $n/2$. | Exact polynomial certificates in general (Section 6 and Appendix A), direct proof for $N=2n$ (Theorem 2.3). |
| Binomial, $c=0$, $n\ge2$ | The integer nearest to $2n/3$. | Janson, Barabesi–Pratelli–Rigo, Sun. |
| Beta-binomial, $0<\rho<1$, $n\ge3$ | $\lvert m^\star-m_\rho\rvert<1$. | Exact interval certificate (Section 7). Analytical proofs for large $n$ and for integer $1/\rho$ (Theorems C.9 and C.10). |
| Beta-binomial, $\rho\ge1$, $n\ge2$ | The unique minimizer is $n-1$. | Analytical proof (Theorem 1.2(iii)). |

![Structure of the proofs (Figure 2 of the manuscript)](assets/proof_structure.png)

## Further results

- **An exact hypergeometric minimizer at fixed sampling fraction.** Fix $n/N=a/d<1/2$ in lowest terms and let $g=\gcd(N,n)$. For all sufficiently large $g$, the unique minimizing number of marked items is
  $$K^\star=d\left\lfloor\frac{2N-n}{3d}+\frac12-\frac{N-2n}{15a(N-n)}\right\rfloor.$$
  This is Theorem 1.4. Choosing between the two neighbors for arbitrary finite parameters remains open.
- **Analytical weak-reinforcement proofs.** Theorem C.9 gives localization for all sufficiently large $n$, uniformly in $0<\rho<1$. Theorem C.10 applies for every $n\ge3$ when $1/\rho$ is an integer at least two.
- **An exact rule for the auxiliary family $Q$.** Theorem 8.9 determines its unique minimizer for fixed rational $\theta>0$, $\theta\ne1$, and sufficiently large $n$. The threshold is $r_n=n(1+2\theta)/(3(1+\theta))+(2-17\theta)/(30\theta)$, with a third-order sign test when $r_n$ is an integer. The auxiliary beta-binomial distribution in $Q$ has a $+1$ shift in its second shape parameter. The [symbolic cross-check](verification/cross_checks/interpolating_family/critical_q.py) reproduces the expansion coefficients.

## Illustrations

These figures complement the manuscript. They show computed values and are not used in the proofs.

### Overview

![Markov–Pólya profiles and minimizers across reinforcement regimes](assets/markov_polya_overview.png)

> Figure 1 of the manuscript, for $n=30$. Left: $P(X_m\le m)$ in each regime, with circled minimizers. Right: minimizer proportion $m^\star/n$ as a function of $\rho$. For $-1/2\le\rho<0$, the hypergeometric examples have $n\mid N$, so the admissible step is $a=1$. For $\rho<-1/2$, the points are $N=36,40,45,50$ and the bars show the interval $(m_\rho\pm a)/n$ of Corollary 1.3.

### Hypergeometric case ($c=-1$, $2n\le N$)

![Exact hypergeometric minimizers and which neighbor of the target wins](assets/fig_location.png)

> (a) Exact minimizers $K^\star/N$ for all $N\le200$ with $\gcd(N,n)\ge2$, colored by $n$. The horizontal bands far from the line $(2-n/N)/3$ come from small values of $\gcd(N,n)$, for which few values of $K$ are admissible. (b) For $n\mid N$, the minimizer is one of the two integers next to $\kappa=m_\rho$: blue for $\lfloor\kappa\rfloor$, orange for $\lceil\kappa\rceil$. The dashed curve is the second-order threshold. For fixed $n/N<1/2$ and large $n$, Theorem 1.4 now proves this rule; for finite $n$ it remains a prediction.

![How the cell criterion locates the minimizer, hypergeometric case](assets/fig_crossing.png)

> How to read the proof, for $n=10,110,900$ and $N=3n$. Top: $P(X_k\le k)$ at the integer means $k$. Each arrow is one step, blue when the probability decreases and orange when it increases. The minimizer (circle) can lie to the right of the target $\kappa=5n/9$, to its left, or on it when $\kappa$ is an integer. Bottom: each step as one bar, positive exactly when the probability decreases ($J_k>1$, Lemma 3.3). The bars change sign once, and the minimizer lies in the window $(\kappa-1,\kappa+1)$ (yellow).

### Beta-binomial case ($c>0$, $0<\rho<1$)

![Exact beta-binomial minimizers and deviation map](assets/fig_bb_location.png)

> (a) Exact minimizers $m^\star/n$ for $3\le n\le100$, colored by $n$. (b) Deviation $m^\star-m_\rho$ in the $(\rho,n)$ plane. It stays in $(-1,1)$, as stated in Theorem 1.2(ii). In the dark region near $\rho=1$, $m^\star=n-1$ while $m_\rho$ approaches $n$.

![How the cell criterion locates the minimizer, beta-binomial case](assets/fig_bb_crossing.png)

> Same reading for the beta-binomial distribution with $\rho=1/2$ and target $\tilde\kappa=m_\rho=5n/6$. Both figures are produced by [make_crossing_figures.py](assets/make_crossing_figures.py).

### Comparison across regimes

![Interpolating family, choice between the two neighbors, and minimum probabilities](assets/fig_particularities.png)

> (a) Interpolating family $Q_k^{(n,\theta)}$ for $n=30,160,1000$. The localization around $\kappa$ is proved for every $n\ge3$ when $\theta\ge1$ (green; Proposition 1.7). For $\theta<1$, Theorems 8.6 and 8.9 treat fixed $\theta$ with large $n$ and the limit $\theta\to0^+$, where $k^\star$ is within one unit of $n/e$. The remaining values of $n$ and $\theta$ are open (Open Question 3). (b) Beta-binomial case, $20\le n\le100$: which neighbor of $m_\rho$ is the minimizer, as a function of the fractional part of $m_\rho$. The dashed curve $\frac12+\frac{1+2\rho}{15(1+\rho)}$ is an asymptotic heuristic. (c) Minimum of $P(X_m\le m)$ over $m$ for $n=10,30,100,10000$, with its limits as $n\to\infty$: $1/2$ for $\rho\le1$ and $1-(1+\rho)^{-1/\rho}$ for $\rho\ge1$.

## Reproduce the checks

| Certificate | Reference | Exact check |
| :--- | :--- | :--- |
| `small_n` | Theorem A.1 | 7,091 Bernstein intervals. |
| `large_n_left` and `large_n_right` | Proposition 6.6 | 102,960 and 294,000 positive Bernstein coefficients. |
| `beta_binomial` | Lemma 7.1 | 19,428 signed boxes and 181 empty boxes, covering 1,608 cases. |

```sh
cd verification
python -m pip install -r requirements.txt
python verify_all.py
```

See the [verification guide](verification/README.md) for regeneration and cross-checks. The [Zenodo archive](https://doi.org/10.5281/zenodo.25458191) stores the released versions of this repository, including the code and certificates.

## Build the manuscript

```sh
cd paper
latexmk -pdf chvatal-markov-polya.tex
```

## Citation

```bibtex
@misc{portier2026chvatal,
  title     = {Chv{\'a}tal's Problem for the Markov--P{\'o}lya Distribution: Hypergeometric and Beta-Binomial Cases},
  author    = {Portier, Adrien},
  year      = {2026},
  publisher = {alphaXiv},
  doi       = {10.83249/jv5s-6s42},
  url       = {https://www.alphaxiv.org/abs/2612.chvatal-markov-polya-distribution}
}
```
