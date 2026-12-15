"""Convergence study for the compact BDF2-theta ADI scheme (NumPy/SciPy).

Solves the 2D space-fractional complex Ginzburg-Landau equation on (-1,1)^2 x (0,1]

    u_t - (nu + i*eta) (d^alpha/d|x|^alpha + d^beta/d|y|^beta) u
        + (kappa + i*zeta) |u|^2 u - gamma u = f

with exact solution u = (1-x^2)^4 (1-y^2)^4 exp(i t). The source f uses the
closed form of the fractional Laplacian of (1-x^2)_+^p (Dyda, 2012), so the
test is a genuine manufactured solution. Each run refines (h, tau) as in the
manuscript, (1/32, 1/5) -> (1/64, 1/20) -> (1/128, 1/80), plus (1/256, 1/320), so tau ~ h^2 and
O(tau^2 + h^4) shows up as fourth order in h.

    python convergence_study.py            # table + convergence_plot.png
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


def solve(alpha, beta, h, tau, theta=0.0, T=1.0):
    x = np.arange(-1, 1 + h / 2, h)[1:-1]          # interior nodes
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

    phx, phy = (1 - x ** 2) ** P, (1 - x ** 2) ** P
    rx, ry = riesz_of_bump(x, alpha), riesz_of_bump(x, beta)
    space = np.outer(phx, phy)
    exact = lambda t: space * np.exp(1j * t)

    def f(t):
        u = exact(t)
        lap = (np.outer(rx, phy) + np.outer(phx, ry)) * np.exp(1j * t)
        return 1j * u - C * lap + D * np.abs(u) ** 2 * u - GAM * u

    ts = np.linspace(0, T, K + 1)
    U = [exact(0.0)]

    # First step: linearized backward Euler, solved with GMRES preconditioned by the ADI factors.
    lx1, ly1 = lu_factor(Ax - tau * C * Bx), lu_factor(Ay - tau * C * By)
    op = LinearOperator((M * M, M * M), dtype=complex,
                        matvec=lambda v: (A(v.reshape(M, M)) - tau * C * Lam(v.reshape(M, M))).ravel())
    pre = LinearOperator((M * M, M * M), dtype=complex,
                         matvec=lambda v: lu_solve(ly1, lu_solve(lx1, v.reshape(M, M)).T).T.ravel())
    rhs = A(U[0]) + tau * A(N(U[0]) + f(ts[1]))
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
             + (1 - theta) * A(N(ut) + f(ts[n + 1])) + theta * A(N(uc) + f(ts[n])))
        psi = lu_solve(ly, lu_solve(lx, R).T).T
        U.append(2 * tau / (3 - 2 * theta) * psi + uh)

    errs = [h * np.linalg.norm(U[n] - exact(ts[n])) for n in range(K + 1)]
    return max(errs)


def main():
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt

    grids = [(32, 5), (64, 20), (128, 80), (256, 320)]
    cases = [(1.2, 1.8), (1.5, 1.5), (1.8, 1.2)]
    fig, ax = plt.subplots(figsize=(5, 4))
    print('| (alpha, beta) | h | tau | max L2 error | order |')
    print('|---|---|---|---|---|')
    for a, b in cases:
        errs = []
        for n, m in grids:
            e = solve(a, b, 1 / n, 1 / m)
            order = '' if not errs else f'{np.log(errs[-1] / e) / np.log(2):.2f}'
            errs.append(e)
            print(f'| ({a}, {b}) | 1/{n} | 1/{m} | {e:.3e} | {order} |', flush=True)
        ax.loglog([1 / n for n, _ in grids], errs, 'o-', label=f'α={a}, β={b}')
    hs = np.array([1 / n for n, _ in grids])
    ax.loglog(hs, errs[0] * (hs / hs[0]) ** 4, 'k--', label='slope 4')
    ax.set_xlabel('h  (τ ∝ h²)'); ax.set_ylabel('max discrete L² error')
    ax.legend(); ax.grid(True, which='both', alpha=0.3)
    fig.tight_layout(); fig.savefig('convergence_plot.png', dpi=150)


if __name__ == '__main__':
    main()
