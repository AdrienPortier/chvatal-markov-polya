# Computer-assisted steps of the paper

Three steps of the proofs in `paper/chvatal-markov-polya.tex` are finite computations. They are published here as
**certificates**, all in the same format, each with a **generator** (which searches for the
certificate) and a **checker** (which re-verifies it in exact arithmetic, without redoing the search).
The primary checkers are in Python and use exact arithmetic for all sign decisions.

| Certificate | Statement of the paper | What one record says | The step fails if |
|---|---|---|---|
| `small_n` | Appendix A, theorem "Small sample sizes": hypergeometric case, 3 ≤ n ≤ 200, all θ ≥ 1 | a polynomial in η = 1/θ is positive on an η-interval (Bernstein test) | some critical interval is not covered, or the test fails on a piece |
| `large_n_left`, `large_n_right` | Section 6, proposition "Certificates": hypergeometric case, n ≥ 201, all θ ≥ 1 | one exact coefficient of a polynomial G(u, e, t), u = 201/n | some Bernstein coefficient of G on [0,1]³ is ≤ 0 |
| `beta_binomial` | Section 8, lemma "Exact interval certificate": beta-binomial case, 0 < ρ < 1, **all** n ≥ 3 | on a box of parameters, the exact interval enclosure of the sign expression has the required strict sign, or the box contains no admissible parameter | some box of the cover is undecided, or the boxes do not cover the domain |

**How a finite computation covers infinitely many n.** For n ≥ 201 the variable is u = 201/n ∈ (0, 1]; the
limit n → ∞ is u = 0, and the polynomial is checked on the whole closed box. For the beta-binomial case
the variables are x = 1/k, y = 1/r, z = r/k (r = n − 1 − k): when k, r ≥ 52 they range over a compact box
whose boundary x = y = 0 is n = ∞, and the infinite sums are cut at 52 terms with tail bounds valid for
all k, r; when k or r is below 52 it takes finitely many values. Each box is decided at once by interval
arithmetic with outward rounding.

## Usage

```sh
pip install -r requirements.txt          # python-flint, sympy
python3 verify_all.py                    # check all certificates (about 15 min on 4 cores, mostly for small_n)
python3 verify_all.py --regenerate       # rebuild them from scratch first (about 1 h more)
```

`verify_all.py` ends with one line per certificate, `VALID` or `FAILED`, and writes the details to
`results/<certificate>.json` (counts, minimum Bernstein coefficient, SHA-256 of the certificate file).

## Format (`certlib.py`)

A certificate is a gzip-compressed JSON Lines file in `certificates/`:
the first line is a header (`format`, `certificate`, `paper`, `claim`, `record`), then one record per line,
then `{"end": true, "records": N}`. Rational numbers are written exactly as strings `"p/q"`.
For `small_n` and `beta_binomial` the records are the leaves of a bisection, in depth-first order:
the checker recomputes the list of cases and their initial domains, replays the bisection to check that
the leaves cover each domain exactly, and re-evaluates every leaf.

## Folders

- `small_n/`: `poly.py` (the polynomials N, D of Appendix A and the critical η-intervals), `generate.py`, `check.py`.
- `large_n/`: `derivation/` builds F_L and F_R exactly from the bounds of Section 6, storing all intermediate polynomials and constants as plain-text JSON files (`io_json.py`, no pickle); `generate.py` runs it and exports G; `check.py` computes the Bernstein coefficients.
- `beta_binomial/`: `sign.py` (exact dyadic interval arithmetic, step 2⁻⁴⁰, and the sign expression of Section 8), `generate.py`, `check.py`.
- `cross_checks/`: a PARI/GP implementation of the hypergeometric case (`independent_pari_gp/`), a root-isolation check for n ≤ 200 (`small_n_previous/`), and the C++ interval verifier used in Section 8, with two alternative domain splits (`beta_binomial_cpp/`). The Python certificate `beta_binomial` reproduces the C++ run box for box.
- `cross_checks/interpolating_family/critical_q.py`: symbolic check of the second- and third-order coefficients used in Theorem 11.6, including the two threshold substitutions. Run it with SymPy installed.
