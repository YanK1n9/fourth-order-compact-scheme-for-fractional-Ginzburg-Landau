# Fourth-Order Compact ADI Scheme for the 2D Space-Fractional Ginzburg–Landau Equation

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25333555.svg)](https://doi.org/10.5281/zenodo.25333555)

MATLAB and Python (NumPy/SciPy) implementation of a linearized fourth-order compact finite-difference scheme for the two-dimensional space-fractional complex Ginzburg–Landau equation with Riesz derivatives.

二维空间分数阶复金茨堡–朗道方程的线性化四阶紧致差分格式（BDF2-θ 时间离散 + 紧致分数阶中心差分 + ADI 快速求解）的 MATLAB 与 Python 实现。

## Method

| Component | Choice |
|---|---|
| Time | BDF2-θ, linearized by extrapolation |
| Space | Fractional centered difference with a fourth-order compact operator (1 < α, β ≤ 2) |
| Solver | Multi-step compact ADI; 1D Toeplitz systems solved directly by the Gohberg–Semencul formula, O(M² log M) per step |
| Theory | Solvability, stability and convergence of both the unsplit and the ADI scheme, O(τ² + h⁴) in the discrete L² norm (energy method), for 0 ≤ θ ≤ ν/(ν + \|ν + iη\|) |

## Numerical verification

Test problem on (−1,1)² × (0,1] with exact solution u = (1−x²)⁴(1−y²)⁴ e^{it} (ν = η = κ = 1, ζ = 2, γ = 3, θ = 0). The source term f is built from the closed-form fractional Laplacian of (1−x²)⁴ (Dyda, 2012), so the test is a true manufactured solution.

**The compact operator must act on f including its boundary values.** u vanishes on the boundary but its fractional Laplacian does not, so f(±1, y) ≠ 0, and the compact stencil at the first and last interior nodes uses those values. Applying the compact operator to the interior values of f only leaves an O(1) truncation error next to the boundary, and the spatial order drops to about 1.5. Both `convergence_study.py` and `ADI_BDF2_theta8.m` now apply it on the full grid.

The space and time orders are measured separately (`convergence_study.py`, about 10 minutes). Refining with τ ∝ h², as in earlier versions of this repository and in the manuscript, does not test the spatial order: the time error dominates on those grids.

**Space** (τ = 1/4000, 1/16000 at h = 1/64; max discrete L² error over t ∈ [0, 1]):

| h | error, (α, β) = (1.5, 1.5) | order |
|---|---|---|
| 1/8 | 3.310×10⁻⁴ | – |
| 1/16 | 1.912×10⁻⁵ | 4.11 |
| 1/32 | 1.113×10⁻⁶ | 4.10 |
| 1/64 | 6.406×10⁻⁸ | 4.12 |

**Time** (h = 1/64; ‖U_τ(1) − U_{τ/2}(1)‖, in which the spatial error cancels):

| τ | difference, (α, β) = (1.5, 1.5) | order |
|---|---|---|
| 1/10 | 5.975×10⁻³ | – |
| 1/20 | 1.881×10⁻³ | 1.67 |
| 1/40 | 4.942×10⁻⁴ | 1.93 |
| 1/80 | 1.258×10⁻⁴ | 1.97 |
| 1/160 | 3.171×10⁻⁵ | 1.99 |

![Convergence plot](convergence_plot.png)

(α, β) = (1.2, 1.8) and (1.8, 1.2) give identical results because the test solution is symmetric in x and y (orders 4.07, 4.06, 4.08 in space). With p = 4 the zero extension of (1−x²)⁴ is only C³ at x = ±1, yet the global error still converges at fourth order; `experiments.py` repeats the test with the smoother, non-symmetric (1−x²)⁸(1−y²)⁹ and also gets 4.00. Full tables: [`convergence_table.md`](convergence_table.md).

## Manuscript

The rewritten manuscript is in [`manuscript/`](manuscript), in English ([`paper_en.pdf`](manuscript/paper_en.pdf)) and Chinese ([`paper_zh.pdf`](manuscript/paper_zh.pdf)), with LaTeX sources (compile with `xelatex`). Compared with the earlier draft (the PDF in the repository root), it has a new abstract and introduction, a new energy identity for BDF2-θ, an estimate for the complex coefficient ν + iη, the fast solver, and numerical results that test the spatial and temporal orders separately. The references were checked against Crossref. Upload materials with filled-in metadata are in [`manuscript/arxiv/`](manuscript/arxiv), [`manuscript/zenodo/`](manuscript/zenodo) and [`manuscript/chinaxiv/`](manuscript/chinaxiv). The preprint is archived on Zenodo: [10.5281/zenodo.25639865](https://doi.org/10.5281/zenodo.25639865). To cite this work, use the "Cite this repository" button (from [`CITATION.cff`](CITATION.cff)).

## Fast solver and further experiments

`fgl_fast.py` solves the same scheme with FFT-based Toeplitz products. Each 1D system of the ADI factorization is solved directly by the Gohberg–Semencul formula at O(M² log M) cost per step; a τ(DST)-preconditioned COCG solver is also included. `experiments.py` runs space and time order tests with a non-symmetric solution, the effect of θ, CPU timings and a Benjamin–Feir pattern example. Results are in `results/`, with a summary (in Chinese) in [`RESULTS.md`](RESULTS.md).

## Run

```bash
pip install numpy scipy matplotlib
python convergence_study.py > convergence_table.md   # also writes convergence_plot.png
python experiments.py space time theta pattern        # fast solver experiments, writes results/
```

`ADI_BDF2_theta8.m` (MATLAB R2022 or later, no toolboxes) runs one case and prints the maximum L² error. With the same h and τ it reproduces the errors of `convergence_study.py`; for example h = 1/32, τ = 1/1000 gives 2.589×10⁻⁶ in both. Parameters at the top of the script:

| Variable | Meaning | Default |
|---|---|---|
| `alpha`, `beta` | fractional orders (1 < α, β < 2) | 1.5, 1.5 |
| `h` | spatial step | 1/64 |
| `dt` | time step | 1/20 |
| `theta` | BDF2-θ parameter (0 = standard BDF2) | 0 |

Earlier versions of the MATLAB script built the source term only for the first time step, applied A_y on the x side of Λ (wrong when α ≠ β), and dropped the boundary values of f. All three are fixed.

## Files

- `convergence_study.py` — reference implementation: manufactured solution, compact ADI solver, space and time convergence tables and plot
- `convergence_table.md`, `convergence_plot.png` — output of the study
- `ADI_BDF2_theta8.m` — MATLAB implementation of the same scheme
- `fgl_fast.py`, `manufactured.py`, `experiments.py` — fast FFT/Gohberg–Semencul solver and experiments; outputs in `results/`, `logs/`, summary in `RESULTS.md`
- `exact8.m` — exact solution of the test problem (for reference; the scripts build it inline)
- `manuscript/` — rewritten manuscript (English and Chinese, LaTeX + PDF)
- `空间分数阶金茨堡朗道方程的四阶紧致差分格式.pdf` — earlier draft of the manuscript (superseded by `manuscript/`)

## Authors

Guoyan Wang, Yang Liu — School of Mathematical Sciences, Inner Mongolia University (undergraduate research).
