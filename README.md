# Complete Resolution of Sheth and Voo's Conjecture on Derivatives of Completed Quadratic Dirichlet L-Functions

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25092990.svg)](https://doi.org/10.5281/zenodo.25092990)

**Author:** Gaurang Kumar (`hapybeing`)

**Target:** Conjecture 1.5 and Section 1.1 open growth-rate question of A. Sheth and W. Voo, *Super-positivity via Dirichlet theta functions* ([arXiv:2611.12152](https://arxiv.org/abs/2611.12152), November 2026).

## Main Results

1. **Unconditional Saddle-Point Asymptotic (Theorem 1.1):** Exact Lambert-$W$ asymptotic formula for $\Lambda^{(2m)}(\tfrac{1}{2}, \chi)$ as $m \to \infty$ for every primitive quadratic Dirichlet character $\chi$, with exact constant $C_\varepsilon = 2^{(5+2\varepsilon)/4}\pi^{(1-2\varepsilon)/4}$, universal $N^{1/4}$ scaling, and super-polynomial $O(2^{-2m/w})$ control of the $n \ge 2$ theta tail.

2. **Unconditional Proof of Conjecture 1.5(1) (Theorem 1.2):** For every primitive quadratic character $\chi$ of conductor $N \ge 3$ and every real $x \ge m_0(N) := \max(115, \lceil 2(\log N + 5)^2 \rceil)$, $f_\chi(x) > 0$, $f_\chi'(x) > 0$, and $f_\chi''(x) > 0$ unconditionally.

3. **Complete Resolution of Conjecture 1.5(2) & Exact** $N > 97$ **Classification under GRH (Theorem 1.3):** Via a 5-line elementary symmetric tail bound and Bennett–Martin–O'Bryant–Rechnitzer (2021), $R_m(\chi) > 1$ analytically for all $N \ge 140$ ($m \ge 1$) and $N \ge 6350$ ($m \ge 0$). Finite verification of $3 \le N \le 6350$ proves that precisely **31** primitive quadratic characters have a turning point (all with $N \le 97$, largest $D = 97$).

4. **Iterated Log-Tail Total-Positivity Hierarchy (Theorem 1.4):** Lifts unconditional (zero-GRH) verification of both super-positivity and Conjecture 1.5(2) on $|D| \le 5000$ from 62.14% to **100.00%** at depth $k = 3$.

5. **Disproof of Log-Convexity (Proposition 1.5):** $R_{m+1} < R_m$ fails for 23.59% of fundamental discriminants $|D| \le 50{,}000$ (first odd $D = -43$, first even $D = 173$).

## Reproducing the Verification

```bash
pip install numpy mpmath
python3 verify_sheth_voo_conjecture.py
```

## Citation

> Kumar, G. (2026). *Complete Resolution of Sheth and Voo's Conjecture on Derivatives of Completed Quadratic Dirichlet L-Functions* (v1.0.0). Zenodo. https://doi.org/10.5281/zenodo.25092990
