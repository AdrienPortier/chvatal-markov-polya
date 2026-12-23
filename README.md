# Chvátal's Problem for the Markov–Pólya Distribution: Hypergeometric and Beta-Binomial Cases

**Adrien Portier**

[![Paper PDF](https://img.shields.io/badge/Paper-PDF-b31b1b.svg)](paper/chvatal-markov-polya.pdf)
[![Certificate archive](https://zenodo.org/badge/DOI/10.5281/zenodo.25458191.svg)](https://doi.org/10.5281/zenodo.25458191)
[![License: Apache-2.0](https://img.shields.io/badge/License-Apache--2.0-blue.svg)](LICENSE)

The [current manuscript](paper/chvatal-markov-polya.pdf) studies which admissible integer mean $m$ minimizes $P(X_m\le m)$ in the Markov–Pólya family. This repository contains the [LaTeX source](paper/chvatal-markov-polya.tex), exact certificates, generators and checkers.

## Localization

Write $\rho=nc/N$, let $m_\rho=n(2+\rho)/3$, and set $a=n/\gcd(N,n)$ in the hypergeometric case. Theorem 1.3 gives unimodality for the hypergeometric and beta-binomial branches. When the target in a localization bound is admissible, it is the unique minimizer.

| Regime | Minimizer | Proof |
| :--- | :--- | :--- |
| Hypergeometric, $c=-1$, $2n\le N$, $n\ge3$ | $\lvert m^\star-m_\rho\rvert<a$. At $N=2n$, the minimizers are the nearest integers to $n/2$. | Exact polynomial certificates in general (Section 6 and Appendix A), direct proof for $N=2n$ (Theorem 9.2). |
| Binomial, $c=0$, $n\ge2$ | The integer nearest to $2n/3$. | Janson, Barabesi–Pratelli–Rigo, Sun. |
| Beta-binomial, $0<\rho<1$, $n\ge3$ | $\lvert m^\star-m_\rho\rvert<1$. | Exact interval certificate (Section 8). Analytical proofs for large $n$ and for integer $1/\rho$ (Theorems 5.14 and 7.1). |
| Beta-binomial, $\rho\ge1$, $n\ge2$ | The unique minimizer is $n-1$. | Analytical proof (Theorem 1.3(iii)). |

![Proof map from Figure 1 of the manuscript](assets/proof_structure.png)

## What this revision adds

- **An exact hypergeometric minimizer at fixed sampling fraction.** Fix $n/N=a/d<1/2$ in lowest terms and let $g=\gcd(N,n)$. For all sufficiently large $g$, the unique minimizing number of marked items is
  $$K^\star=d\left\lfloor\frac{2N-n}{3d}+\frac12-\frac{N-2n}{15a(N-n)}\right\rfloor.$$
  Theorem 11.2 supplies the rounding correction. Choosing between the two neighbors for arbitrary finite parameters remains open.
- **Analytical weak-reinforcement proofs.** Theorem 5.14 gives localization for all sufficiently large $n$, uniformly in $0<\rho<1$. Theorem 7.1 applies for every $n\ge3$ when $1/\rho$ is an integer at least two.
- **An exact rule for the auxiliary family $Q$.** Theorem 11.6 determines its unique minimizer for fixed rational $\theta>0$, $\theta\ne1$, and sufficiently large $n$. The threshold is $r_n=n(1+2\theta)/(3(1+\theta))+(2-17\theta)/(30\theta)$, with a third-order sign test when $r_n$ is an integer. The auxiliary beta-binomial law in $Q$ has a $+1$ shift in its second shape parameter. The [symbolic cross-check](verification/cross_checks/interpolating_family/critical_q.py) reproduces the expansion coefficients.

## Illustrations

![Markov–Pólya profiles and minimizers across reinforcement regimes](assets/markov_polya_overview.png)

The profiles and location band use the examples sampled in the figure. The hypergeometric localization width in Theorem 1.3 is the admissible step $a$.

- [Hypergeometric minimizers](assets/fig_location.png) and [cell sign changes](assets/fig_crossing.png).
- [Weak-reinforcement minimizers](assets/fig_bb_location.png) and [cell sign changes](assets/fig_bb_crossing.png).
- [Interpolating family, rounding and minimum probabilities](assets/fig_particularities.png). The curves include numerical illustrations and asymptotic predictions. See Sections 11 and 12 for their scope.

## Reproduce the checks

| Certificate | Reference | Exact check |
| :--- | :--- | :--- |
| `small_n` | Theorem A.1 | 7,091 Bernstein intervals. |
| `large_n_left` and `large_n_right` | Proposition 6.6 | 102,960 and 294,000 positive Bernstein coefficients. |
| `beta_binomial` | Lemma 8.1 | 19,428 signed boxes and 181 empty boxes, covering 1,608 cases. |

```sh
cd verification
python -m pip install -r requirements.txt
python verify_all.py
```

See the [verification guide](verification/README.md) for regeneration and cross-checks. The [Zenodo archive](https://doi.org/10.5281/zenodo.25458191) preserves the earlier code and certificates.

## Build the manuscript

```sh
cd paper
latexmk -pdf chvatal-markov-polya.tex
```
