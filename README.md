# Fourth-Order Compact ADI Scheme for the 2D Space-Fractional Ginzburg–Landau Equation

MATLAB implementation of a linearized fourth-order compact finite-difference scheme for the two-dimensional space-fractional complex Ginzburg–Landau equation with Riesz derivatives.

二维空间分数阶复金茨堡–朗道方程的线性化四阶紧致差分格式（BDF2-θ 时间离散 + 紧致分数阶中心差分 + ADI 快速求解）的 MATLAB 实现。

## Method

| Component | Choice |
|---|---|
| Time | BDF2-θ, linearized by extrapolation |
| Space | Fractional centered difference with a fourth-order compact operator (1 < α, β ≤ 2) |
| Solver | Multi-step compact ADI |
| Theory | Stability and convergence in the discrete L² norm, O(τ² + h⁴) under the optimal step ratio (energy method) |

## Numerical verification

Test problem on (−1,1)² × (0,1] with exact solution u = (1−x²)⁴(1−y²)⁴ e^{it} (ν = η = κ = 1, ζ = 2, γ = 3, θ = 0). The source term f is built from the closed-form fractional Laplacian of (1−x²)⁴ (Dyda, 2012), so the test is a true manufactured solution. Steps are refined with τ ∝ h², so O(τ² + h⁴) appears as fourth order in h.

Reproduced with `convergence_study.py` (max discrete L² error over t ∈ [0, 1]):

| h | τ | error, (α, β) = (1.5, 1.5) | order |
|---|---|---|---|
| 1/32 | 1/5 | 3.57×10⁻² | – |
| 1/64 | 1/20 | 4.17×10⁻³ | 3.10 |
| 1/128 | 1/80 | 3.44×10⁻⁴ | 3.60 |
| 1/256 | 1/320 | 2.44×10⁻⁵ | 3.82 |

![Convergence plot](convergence_plot.png)

(α, β) = (1.2, 1.8) and (1.8, 1.2) give the same errors to three digits (the test solution is symmetric in x and y) with orders 3.05, 3.60, 3.81. The observed order rises toward 4 as the grid is refined. At these grids the time error dominates. Full table: [`convergence_table.md`](convergence_table.md). The manuscript (PDF, in Chinese) reports orders of 3.94–4.01 on the first three grids. This reproduction is pre-asymptotic there and only approaches 4 on the finer grid.

## Run

Convergence study (Python 3, NumPy, SciPy, Matplotlib; about 5 minutes, mostly the h = 1/256 level):

```bash
pip install numpy scipy matplotlib
python convergence_study.py > convergence_table.md   # also writes convergence_plot.png
```

`ADI_BDF2_theta8.m` is the original MATLAB script (R2022), kept for reference. It manufactures the source term only for the first time step, so its printed error does not decrease under refinement; a line-by-line NumPy port gives L² errors of order 1 on every grid. Its Λ operator also applies A_y on the x side, which matters only when α ≠ β. `convergence_study.py` fixes both. Parameters at the top of the MATLAB script:

| Variable | Meaning | Default |
|---|---|---|
| `alpha`, `beta` | fractional orders | 1.5, 1.5 |
| `h` | spatial step | 1/64 |
| `dt` | time step | 1/20 |
| `theta` | BDF2-θ parameter (0 = standard BDF2) | 0 |

The MATLAB script prints the maximum L² error and plots the error over time. `exact8.m` holds the exact solution.

## Files

- `convergence_study.py` — verified implementation: manufactured solution, compact ADI solver, convergence table and plot
- `convergence_table.md`, `convergence_plot.png` — output of the study
- `ADI_BDF2_theta8.m` — original MATLAB script (see the note above)
- `exact8.m` — exact solution of the test problem
- `空间分数阶金茨堡朗道方程的四阶紧致差分格式.pdf` — manuscript with derivation, stability/convergence proofs and numerical results

## Authors

Guoyan Wang, Yang Liu — School of Mathematical Sciences, Inner Mongolia University (undergraduate research).
