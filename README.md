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

Test problem on (−1,1)² × (0,1] with exact solution u = (x+1)⁴(x−1)⁴(y+1)⁴(y−1)⁴ e^{it}.
Refining (h, τ) from (1/32, 1/5) to (1/64, 1/20) to (1/128, 1/80) reduces the L² error from about 3×10⁻² to about 1×10⁻⁴; the observed order is 3.94–4.01 for (α, β) ∈ {(1.2, 1.8), (1.5, 1.5), (1.8, 1.2)}, matching the theory. Full table and proofs: see the PDF in this repository (in Chinese).

## Run

Requires MATLAB (tested with R2022). Open `ADI_BDF2_theta8.m` and run it. Parameters at the top of the script:

| Variable | Meaning | Default |
|---|---|---|
| `alpha`, `beta` | fractional orders | 1.5, 1.5 |
| `h` | spatial step | 1/64 |
| `dt` | time step | 1/20 |
| `theta` | BDF2-θ parameter (0 = standard BDF2) | 0 |

The script prints the maximum L² error and plots the error over time. `exact8.m` holds the exact solution.

## Files

- `ADI_BDF2_theta8.m` — scheme, ADI solver and error evaluation
- `exact8.m` — exact solution of the test problem
- `空间分数阶金茨堡朗道方程的四阶紧致差分格式.pdf` — manuscript with derivation, stability/convergence proofs and numerical results

## Authors

Guoyan Wang, Yang Liu — School of Mathematical Sciences, Inner Mongolia University (undergraduate research).
