# Residual complexity of Lipschitz monotone operators: From $[1,16]$ to $[27/4,625/49]$ and the sharp $27/4$ affine primal--dual separation

**Authors:** Qian Peng (corresponding author, `qianpeng@student.unimelb.edu.au`) and Peiwei Wu  
**DOI (v1.0.0):** [10.5281/zenodo.25090202](https://doi.org/10.5281/zenodo.25090202) (Concept DOI: [10.5281/zenodo.25090201](https://doi.org/10.5281/zenodo.25090201))

## Overview

This repository contains the manuscript, standalone exact-rational Python verifier, and zero-Mathlib Lean 4 / `nanoda` arithmetic certificates for our results on the dimension-uniform deterministic forward-oracle complexity of minimizing the squared operator residual $\|F(x_{\mathrm{out}})\|^2 / (L^2 \|x_0 - x_\star\|^2)$ for monotone $L$-Lipschitz operators and smooth convex--concave minimax problems after $N$ evaluations:

1. **Unconditional rational forward upper bound (Theorem 1 & Proposition 4):** An explicit anchored relative-error block method with rational coefficients (using $2$-, $3$-, and $10$-query blocks) achieves
   $$
   \frac{\|F(x_{\mathrm{out}})\|^2}{L^2 \|x_0 - x_\star\|^2}
   \le \min\left\{\frac{625}{49 N^2},\; \frac{14}{(N+1)^2}\right\}
   \qquad (N \ge 1),
   $$
   reducing the asymptotic upper constant from $16$ (FEG / Dual-FEG) to $625/49 \approx 12.7551$, with sharpness $625/49$ attained on planar rotations.
2. **Exact affine minimax complexity (Theorem 2):** On all affine monotone $L$-Lipschitz operators (including nonnormal linear parts), the exact dimension-uniform asymptotic constant is $27/4 = 6.75$, derived from the exterior conformal map of the right half-disk ($|\Phi'(0)| = 4/(3\sqrt{3})$) and uniform nonnormal Faber-polynomial approximation. On real normal affine operators, the exact finite-$N$ minimax value is $M_{N+1}^2$ for all deterministic adaptive algorithms (with $M_3^2 = 12 - 8\sqrt{2}$). Combined with Theorem 1, this narrows the general nonlinear constant interval from $[1, 16]$ ($16\times$) to $[27/4, 625/49]$ ($2500/1323 \approx 1.89\times$).
3. **Exact $27/4$ primal--dual oracle separation (Theorem 3):** For quadratic convex--concave saddles with known coordinate split $J = \mathrm{diag}(I, -I)$ and $N$ joint gradient queries, the exact finite-$N$ minimax value is $(2\lfloor N/2\rfloor + 1)^{-2}$ (asymptotic constant $1$) for unrestricted and separate-span algorithms, whereas the common-scalar joint-span class $\mathcal{A}_{\mathrm{sim}}$ retains exact value $M_{N+1}^2$ (asymptotic constant $27/4$) on normal quadratic saddles.
4. **Nonlinear realizations and PEP non-extensibility (Proposition 5 & Section 6):** Globally nonaffine monotone contractions and $C^{1,1}$ nonquadratic saddles preserve the lower bounds $M_{N+1}^2$ and $d_N^{-2}$; a scalar plateau strictly separates the Horner realization of the optimal $N=2$ normal polynomial ($289/400 > 12 - 8\sqrt{2}$); and a three-point counterexample shows pairwise monotone $1$-Lipschitz PEP data need not admit even a one-point global extension.

The exact nonlinear minimax constant in $[27/4, 625/49]$ and the existence of $\lim_{N\to\infty} N^2 V_N$ remain open.

## Repository Layout

- `paper/main.tex` — LaTeX manuscript source.
- `paper/references.bib` — BibTeX bibliography.
- `paper/main.pdf` — Compiled 22-page preprint PDF.
- `verification/verify_pep_sos.py` — Pure standard-library exact-$\mathbb{Q}$ Python verifier (zero floats, zero `assert`).
- `lean/LocalBlocks.lean` — Zero-Mathlib Lean 4 arithmetic certificates (`ResidualBlock.gram3`, `pivots3`, `gram10`, `pivots10`).
- `lean/check_lean.sh` — Reproducible Lean 4 + `leanexport` + independent `nanoda_bin` verification script.

## Reproduction

### 1. Exact-$\mathbb{Q}$ Python Verifier
```bash
python3 -W error -I -B verification/verify_pep_sos.py
python3 -O -W error -I -B verification/verify_pep_sos.py
```
Both runs produce byte-identical output and certify the symbolic potential identity, local sum-of-squares factorizations ($m \in \{2, 3, 10\}$), fully expanded query-history Gram certificates ($N = 1, \dots, 30$), all eight finite-horizon PEP certificates ($N \in \{2, \dots, 8, 10\}$), the $\mathbb{Q}(\sqrt{2})$ two-query extragradient and cubic extremal identities, the cycle lower bounds ($N = 1, \dots, 30$), all 30 rational normal half-disk witnesses, and the nonlinear examples.

### 2. Lean 4 + Independent `nanoda` Kernel Check
Requires Lean 4 (tested with `v4.36.0`), `leanexport`, and `nanoda_bin` on `PATH` (or via `LEAN_TOOLCHAIN_BIN`):
```bash
LEAN_TOOLCHAIN_BIN=/path/to/lean4/bin sh lean/check_lean.sh
```
This compiles `lean/LocalBlocks.lean` without Mathlib, `sorry`, or `native_decide`, exports the four closed theorems `ResidualBlock.gram3`, `ResidualBlock.pivots3`, `ResidualBlock.gram10`, and `ResidualBlock.pivots10`, confirms axiom dependencies strictly within `{propext, Classical.choice, Quot.sound}`, and verifies all exported declarations with `nanoda_bin`.

### 3. Build Manuscript PDF
```bash
tectonic paper/main.tex
```

## Author Contributions and Use of AI

Qian Peng and Peiwei Wu conceived the research program, posed the residual-complexity problem, directed the proof strategy, and take responsibility for the content of the paper. An AI assistant (Antigravity) contributed to proof exploration, verification scripting, Lean 4 formalization, and manuscript drafting.

## License

Code and verification scripts are released under the MIT License (see `LICENSE`). The manuscript is released under CC-BY-4.0.
