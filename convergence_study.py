"""Convergence study for the compact BDF2-theta ADI scheme (NumPy/SciPy).

Solves the 2D space-fractional complex Ginzburg-Landau equation on (-1,1)^2 x (0,1]

    u_t - (nu + i*eta) (d^alpha/d|x|^alpha + d^beta/d|y|^beta) u
        + (kappa + i*zeta) |u|^2 u - gamma u = f

with exact solution u = (1-x^2)^4 (1-y^2)^4 exp(i t). The source f uses the
closed form of the fractional Laplacian of (1-x^2)_+^p (Dyda, 2012), so the
test is a genuine manufactured solution.

The compact operator A = Ax (x) Ay is applied to f on the FULL grid, boundary nodes
included: u vanishes on the boundary but its fractional Laplacian does not, so f(+-1, y) != 0.
Applying A to the interior values of f only leaves an O(1) local truncation error next to
the boundary and the observed spatial order drops to about 1.5.

The space and time orders are measured separately:
  space: h = 1/8 ... 1/64 with tau = 1/4000 (1/16000 at h = 1/64), so the temporal error
         stays well below the spatial error;
  time:  h = 1/64, tau = 1/10 ... 1/160, comparing U_tau(T) with U_{tau/2}(T) so that the
         spatial error cancels.
(Refining with tau ~ h^2 does not test fourth order in space: the time error dominates.)

    python convergence_study.py            # tables + convergence_plot.png
"""
import numpy as np
from scipy.linalg import lu_factor, lu_solve
from scipy.sparse.linalg import LinearOperator, gmres
from scipy.special import gamma as G, hyp2f1

NU, ETA, KAPPA, ZETA, GAM = 1.0, 1.0, 1.0, 2.0, 3.0
C, D = NU + 1j * ETA, KAPPA + 1j * ZETA
P = 4  # exponent in (1 - x^2)^P


def riesz_of_bump(x, mu):
    """d^mu/d|x|^mu of (1-x^2)_+^P = -(-Delta)^{mu/2} (1-x^2)_+^P, for |x| < 1."""
    s = mu / 2
    const = 2 ** mu * G(s + 0.5) * G(P + 1) / (G(0.5) * G(P + 1 - s))
    return -const * hyp2f1(s + 0.5, s - P, 0.5, x ** 2)


def g(mu, k):
    """Fractional centered difference weights g_k^(mu) (g_{-k} = g_k), by the stable recurrence
    g_0 = Gamma(mu+1) / Gamma(mu/2+1)^2,  g_{j+1} = (1 - (mu+1) / (mu/2 + j + 1)) g_j."""
    kmax = int(np.abs(k).max())
    w = np.empty(kmax + 1)
    w[0] = G(mu + 1) / G(mu / 2 + 1) ** 2
    for j in range(kmax):
        w[j + 1] = (1 - (mu + 1) / (mu / 2 + j + 1)) * w[j]
    return w[np.abs(k)]


def solve(alpha, beta, h, tau, theta=0.0, T=1.0, final=False):
    xf = np.linspace(-1, 1, round(2 / h) + 1)      # all nodes, boundary included
    x = xf[1:-1]                                   # interior nodes
    M = len(x)
    K = round(T / tau)
    k = np.arange(M)[:, None] - np.arange(M)[None, :]
    Bx = -h ** -alpha * g(alpha, k)                # ~ d^alpha/d|x|^alpha
    By = -h ** -beta * g(beta, k)
    off = np.eye(M, k=1) + np.eye(M, k=-1)
    Ax = ((12 - alpha) * np.eye(M) + alpha / 2 * off) / 12   # compact operators
    Ay = ((12 - beta) * np.eye(M) + beta / 2 * off) / 12

    A = lambda U: Ax @ U @ Ay
    Lam = lambda U: Bx @ U @ Ay + Ax @ U @ By      # A_y-weighted x-part + A_x-weighted y-part
    N = lambda U: (GAM - D * np.abs(U) ** 2) * U

    a1, b1 = alpha / 24, beta / 24
    def Af(F):
        """Compact operator applied to F given on all nodes; returns interior values."""
        X = (1 - 2 * a1) * F[1:-1] + a1 * (F[:-2] + F[2:])
        return (1 - 2 * b1) * X[:, 1:-1] + b1 * (X[:, :-2] + X[:, 2:])

    ph = (1 - xf ** 2) ** P                        # same bump in x and y
    rx, ry = riesz_of_bump(xf, alpha), riesz_of_bump(xf, beta)
    space_f = np.outer(ph, ph)
    lap_f = np.outer(rx, ph) + np.outer(ph, ry)
    exact = lambda t: space_f[1:-1, 1:-1] * np.exp(1j * t)

    def f(t):
        """Source on the full grid (nonzero on the boundary, where u = 0)."""
        u = space_f * np.exp(1j * t)
        return 1j * u - C * lap_f * np.exp(1j * t) + D * np.abs(u) ** 2 * u - GAM * u

    ts = np.linspace(0, T, K + 1)
    U = [exact(0.0)]

    # First step: linearized backward Euler, solved with GMRES preconditioned by the ADI factors.
    lx1, ly1 = lu_factor(Ax - tau * C * Bx), lu_factor(Ay - tau * C * By)
    op = LinearOperator((M * M, M * M), dtype=complex,
                        matvec=lambda v: (A(v.reshape(M, M)) - tau * C * Lam(v.reshape(M, M))).ravel())
    pre = LinearOperator((M * M, M * M), dtype=complex,
                         matvec=lambda v: lu_solve(ly1, lu_solve(lx1, v.reshape(M, M)).T).T.ravel())
    rhs = A(U[0]) + tau * (A(N(U[0])) + Af(f(ts[1])))
    u1, info = gmres(op, rhs.ravel(), M=pre, rtol=1e-12, atol=0, restart=50, maxiter=200)
    assert info == 0, 'GMRES did not converge'
    U.append(u1.reshape(M, M))

    # BDF2-theta steps with the multistep compact ADI factorization.
    c1 = 2 * tau * (1 - theta) / (3 - 2 * theta) * C
    lx, ly = lu_factor(Ax - c1 * Bx), lu_factor(Ay - c1 * By)
    for n in range(1, K):
        uc, up = U[n], U[n - 1]
        ut = 2 * uc - up
        uh = (4 * (1 - theta) * uc - (1 - 2 * theta) * up) / (3 - 2 * theta)
        R = (C * theta * Lam(uc) + C * (1 - theta) * Lam(uh)
             + (1 - theta) * (A(N(ut)) + Af(f(ts[n + 1])))
             + theta * (A(N(uc)) + Af(f(ts[n]))))
        psi = lu_solve(ly, lu_solve(lx, R).T).T
        U.append(2 * tau / (3 - 2 * theta) * psi + uh)

    if final:
        return U[-1]
    errs = [h * np.linalg.norm(U[n] - exact(ts[n])) for n in range(K + 1)]
    return max(errs)


def main():
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt

    cases = [(1.2, 1.8), (1.5, 1.5), (1.8, 1.2)]
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(9, 4))

    ns = [8, 16, 32, 64]
    tau_of = lambda n: 1 / 4000 if n <= 32 else 1 / 16000
    print('Spatial order (tau = 1/4000, 1/16000 at h = 1/64; max discrete L2 error over t in [0, 1])\n')
    print('| (alpha, beta) | h | max L2 error | order |')
    print('|---|---|---|---|')
    for a, b in cases:
        errs = []
        for n in ns:
            e = solve(a, b, 1 / n, tau_of(n))
            order = '' if not errs else f'{np.log2(errs[-1] / e):.2f}'
            errs.append(e)
            print(f'| ({a}, {b}) | 1/{n} | {e:.3e} | {order} |', flush=True)
        ax1.loglog([1 / n for n in ns], errs, 'o-', label=f'α={a}, β={b}')
    hs = 1 / np.array(ns)
    ax1.loglog(hs, 2 * errs[0] * (hs / hs[0]) ** 4, 'k--', label='slope 4')
    ax1.set_xlabel('h'); ax1.set_ylabel('max discrete L² error'); ax1.set_title('space (τ ≤ 1/4000)')

    n, ms = 64, [10, 20, 40, 80, 160]
    print(f'\nTemporal order (h = 1/{n}, ||U_tau(1) - U_tau/2(1)||, spatial error cancels)\n')
    print('| (alpha, beta) | tau | difference | order |')
    print('|---|---|---|---|')
    for a, b in cases:
        sol = {m: solve(a, b, 1 / n, 1 / m, final=True) for m in ms + [2 * ms[-1]]}
        diffs = []
        for m in ms:
            d = np.linalg.norm(sol[m] - sol[2 * m]) / n
            order = '' if not diffs else f'{np.log2(diffs[-1] / d):.2f}'
            diffs.append(d)
            print(f'| ({a}, {b}) | 1/{m} | {d:.3e} | {order} |', flush=True)
        ax2.loglog([1 / m for m in ms], diffs, 'o-', label=f'α={a}, β={b}')
    ts_ = 1 / np.array(ms)
    ax2.loglog(ts_, 2 * diffs[0] * (ts_ / ts_[0]) ** 2, 'k--', label='slope 2')
    ax2.set_xlabel('τ'); ax2.set_ylabel('‖U_τ(1) − U_τ/2(1)‖'); ax2.set_title(f'time (h = 1/{n})')
    for ax in (ax1, ax2):
        ax.legend(fontsize=8); ax.grid(True, which='both', alpha=0.3)
    fig.tight_layout(); fig.savefig('convergence_plot.png', dpi=150)


if __name__ == '__main__':
    main()
