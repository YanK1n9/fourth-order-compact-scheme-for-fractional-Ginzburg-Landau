# arXiv submission

`arxiv-submission.tar.gz` contains `main.tex` (the English manuscript) and the three figures it uses. It compiles with pdfLaTeX, arXiv's default; no `.bbl` is needed because the bibliography is inline.

## Metadata to enter on arxiv.org

- **Title:** A linearized fourth-order compact BDF2-$\theta$ ADI scheme with a fast Toeplitz direct solver for the two-dimensional space-fractional complex Ginzburg-Landau equation
- **Authors:** Guoyan Wang, Yang Liu
- **Primary category:** math.NA (Numerical Analysis)
- **Cross-list:** cs.NA
- **MSC class:** 65M06, 65M12, 65F05, 35R11
- **Comments:** 15 pages, 3 figures, 5 tables. Code and data: https://github.com/YanK1n9/fourth-order-compact-scheme-for-fractional-Ginzburg-Landau
- **License:** CC BY 4.0 (recommended for open sharing; choose another on the form if preferred)

## Abstract (1845 characters, limit 1920)

We study a linearized finite difference method for the two-dimensional complex Ginzburg-Landau equation with Riesz space-fractional derivatives of orders $1<\alpha,\beta\le 2$. Time is discretized by the two-step BDF2-$\theta$ family, which contains the standard BDF2 method ($\theta=0$); the cubic term is linearized by extrapolation and space is discretized by fractional centered differences combined with a fourth-order compact operator. We prove unique solvability, stability with respect to the initial data and convergence of order $O(\tau^2+h^4)$ in the discrete $L^2$ norm. The analysis is based on a new energy identity for the BDF2-$\theta$ operator, and it treats the complex diffusion coefficient $\nu+i\eta$ explicitly, which leads to the sufficient condition $\theta\le \nu/(\nu+|\nu+i\eta|)$. For an efficient implementation we use a multistep compact ADI factorization, and we prove that the resulting ADI scheme is stable and convergent of the same order under the same condition on $\theta$. Each one-dimensional system is a dense complex symmetric Toeplitz system, which we solve directly with the Gohberg-Semencul formula: after a single Levinson recursion, a solve costs six FFTs, so one time step costs $O(M^2\log M)$ operations and the operators need $O(M)$ memory. Numerical experiments measure the spatial and temporal orders separately and confirm $4$ and $2$. Larger $\theta$ reduces the time error constant by up to $36%$. On a single core the fast solver is up to $2.5$ times faster than dense LU factorization for $M=4095$ unknowns per direction. A Benjamin-Feir unstable example shows how the fractional order changes the cellular patterns. We also point out that the compact operator must be applied to the source term including its boundary values: dropping them reduces the observed spatial order to below two.
