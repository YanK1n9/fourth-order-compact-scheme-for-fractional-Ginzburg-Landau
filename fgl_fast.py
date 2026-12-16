"""Fast solvers for the linearized compact BDF2-theta scheme of the 2D space-fractional
complex Ginzburg-Landau equation

    u_t - (nu + i eta)(d^alpha/d|x|^alpha + d^beta/d|y|^beta) u + (kappa + i zeta)|u|^2 u - gamma u = f

on (xl, xr) x (yl, yr), homogeneous Dirichlet (extension by zero) data.

Spatial operators (interior nodes, U is an Mx x My array, x along rows):
    A(U)   = Ax U Ay                        compact (tridiagonal Toeplitz) operators
    Lam(U) = Bx U Ay + Ax U By              compact fractional Laplacian, Bx ~ d^alpha/d|x|^alpha
Bx, By are dense symmetric Toeplitz (fractional centered differences).

Three solvers for the same time discretization:
    'direct' : the non-split compact scheme, each step solved by GMRES (ADI-LU preconditioned)
    'adi-lu' : multistep compact ADI, 1D systems by dense LU, dense matrix products  -> O(M^3)/step
    'adi-fft': multistep compact ADI, all Toeplitz products by FFT, 1D Toeplitz systems
               solved directly by the Gohberg-Semencul formula (6 FFTs)           -> O(M^2 log M)/step
    'adi-pcg': the same, 1D systems by tau-preconditioned (DST) COCG iterations
    'adi-pcg-strang': the same with Strang's circulant preconditioner
'adi-lu' and 'adi-fft' compute the same discrete solution (up to the iteration tolerance).
"""
import os
import time
import numpy as np
import scipy.fft as sfft
from scipy.linalg import lu_factor, lu_solve, solve_toeplitz
from scipy.sparse.linalg import LinearOperator, gmres
from scipy.special import gamma as G


# ---------------------------------------------------------------- fractional weights
def frac_weights(mu, n):
    """g_0..g_{n-1} of the fractional centered difference (stable recurrence)."""
    w = np.empty(n)
    w[0] = G(mu + 1) / G(mu / 2 + 1) ** 2
    for j in range(n - 1):
        w[j + 1] = (1 - (mu + 1) / (mu / 2 + j + 1)) * w[j]
    return w


# ---------------------------------------------------------------- symmetric Toeplitz via FFT
WORKERS = int(os.environ.get('OMP_NUM_THREADS', '1'))   # threads for scipy.fft


def _fftlen(M):
    """Circulant embedding length >= 2M-1. With M = 2^k - 1 (grids h = 2/2^k) we get
    2(M+1) = 2^(k+1); otherwise the next 5-smooth length."""
    L = 2 * (M + 1)
    return L if (L & (L - 1)) == 0 else sfft.next_fast_len(2 * M - 1)


class SymToeplitz:
    """Symmetric Toeplitz matrix given by its first column t; products with the columns of
    an M x K array via a circulant embedding of length L ~ 2M, O(K M log M)."""

    def __init__(self, t):
        self.t = np.asarray(t)
        self.M = M = len(t)
        self.L = L = _fftlen(M)
        c = np.zeros(L, dtype=complex)
        c[:M] = self.t
        c[L - M + 1:] = self.t[:0:-1]
        self.eig = sfft.fft(c)

    def dense(self):
        k = np.abs(np.arange(self.M)[:, None] - np.arange(self.M)[None, :])
        return self.t[k]

    def matmat(self, X):
        """T X (T acting on the columns of X)."""
        return self.rmat(np.ascontiguousarray(X.T)).T

    def rmat(self, X):
        """X T = (T X^T)^T: T acting along the last (contiguous) axis, the fast layout."""
        F = sfft.fft(X, n=self.L, axis=-1, workers=WORKERS)
        F *= self.eig
        return sfft.ifft(F, axis=-1, workers=WORKERS)[..., :self.M]

    def strang(self):
        """Strang circulant preconditioner (inverse applied by FFT of length M)."""
        M, t = self.M, self.t
        s = t.copy().astype(complex)
        k = np.arange(M)
        hi = k > M // 2
        s[hi] = t[M - k[hi]]
        lam = sfft.fft(s)
        return lambda r: sfft.ifft(sfft.fft(r, axis=-1, workers=WORKERS) / lam, axis=-1, workers=WORKERS)

    def tau(self):
        """tau-matrix preconditioner tau(T) = T - H(T) (H: Hankel part), diagonalized by the
        orthonormal DST-I; with M = 2^k - 1 the DST runs on an FFT of length 2^(k+1)."""
        M, t = self.M, self.t
        c = t.astype(complex).copy()
        c[:M - 2] -= t[2:]                 # first column of tau(T): t_i - t_{i+2}
        e1 = np.zeros(M); e1[0] = 1
        lam = sfft.dst(c, type=1, norm='ortho') / sfft.dst(e1, type=1, norm='ortho')
        S = lambda r: sfft.dst(r, type=1, norm='ortho', axis=-1, workers=WORKERS)
        return lambda r: S(S(r) / lam)


class GSInverse:
    """Inverse of a (complex) symmetric Toeplitz matrix T by the Gohberg-Semencul formula
        T^{-1} = (1/x_0) [ L(x) L(x)^T - L(w) L(w)^T ],   T x = e_1,   w = Z J x,
    L(v): lower-triangular Toeplitz with first column v, J: reversal, Z: down shift.
    x is computed once by Levinson recursion (O(M^2)); each application is 6 FFTs of length L,
    with no iteration. Acts along the last axis (rows layout)."""

    def __init__(self, T):
        M, L = T.M, T.L
        tc = T.t.astype(complex)
        x = solve_toeplitz((tc, tc), np.eye(M, 1, dtype=complex)[:, 0])   # complex SYMMETRIC: pass (c, r)
        w = np.zeros(M, dtype=complex); w[1:] = x[::-1][:-1]
        self.M, self.L, self.x0 = M, L, x[0]
        self.Fx, self.Fw = sfft.fft(x, n=L), sfft.fft(w, n=L)

    def __call__(self, B):
        M, L = self.M, self.L
        F = sfft.fft(B[..., ::-1], n=L, axis=-1, workers=WORKERS)            # J b
        t1 = sfft.ifft(F * self.Fx, axis=-1, workers=WORKERS)[..., :M][..., ::-1]   # L(x)^T b
        t2 = sfft.ifft(F * self.Fw, axis=-1, workers=WORKERS)[..., :M][..., ::-1]   # L(w)^T b
        G = self.Fx * sfft.fft(t1, n=L, axis=-1, workers=WORKERS)
        G -= self.Fw * sfft.fft(t2, n=L, axis=-1, workers=WORKERS)
        return sfft.ifft(G, axis=-1, workers=WORKERS)[..., :M] / self.x0


def cocg(T, b, x0, P, tol=1e-12, maxit=500):
    """Preconditioned conjugate-orthogonal CG for complex symmetric T (P: complex symmetric
    preconditioner, r -> P^{-1} r), solving x T = b for all ROWS of b at once (T symmetric,
    so each row is an independent system). Returns solution, iterations."""
    x = x0.copy()
    r = b - T.rmat(x)
    bn = np.linalg.norm(b, axis=-1)
    bn[bn == 0] = 1
    z = P(r)
    p = z.copy()
    rho = np.einsum('ij,ij->i', r, z)
    for it in range(1, maxit + 1):
        if np.all(np.linalg.norm(r, axis=-1) <= tol * bn):
            return x, it - 1
        q = T.rmat(p)
        pq = np.einsum('ij,ij->i', p, q)
        a = np.divide(rho, pq, out=np.zeros_like(rho), where=pq != 0)[:, None]
        x += a * p
        r -= a * q
        z = P(r)
        rho_new = np.einsum('ij,ij->i', r, z)
        bt = np.divide(rho_new, rho, out=np.zeros_like(rho), where=rho != 0)[:, None]
        rho = rho_new
        p = z + bt * p
    raise RuntimeError('COCG did not converge')


# ---------------------------------------------------------------- problem / discretization
class Problem:
    def __init__(self, alpha, beta, nx, ny=None, box=(-1, 1, -1, 1),
                 nu=1.0, eta=1.0, kappa=1.0, zeta=2.0, gam=3.0):
        ny = nx if ny is None else ny
        xl, xr, yl, yr = box
        self.hx, self.hy = (xr - xl) / nx, (yr - yl) / ny
        self.x = xl + self.hx * np.arange(1, nx)
        self.y = yl + self.hy * np.arange(1, ny)
        self.Mx, self.My = nx - 1, ny - 1
        self.alpha, self.beta = alpha, beta
        self.C, self.D, self.gam = nu + 1j * eta, kappa + 1j * zeta, gam
        self.bx = -self.hx ** -alpha * frac_weights(alpha, self.Mx)
        self.by = -self.hy ** -beta * frac_weights(beta, self.My)
        self.ax = np.zeros(self.Mx); self.ax[0] = (12 - alpha) / 12
        self.ay = np.zeros(self.My); self.ay[0] = (12 - beta) / 12
        if self.Mx > 1: self.ax[1] = alpha / 24
        if self.My > 1: self.ay[1] = beta / 24

    def N(self, U):
        return (self.gam - self.D * np.abs(U) ** 2) * U


def _tri(c0, c1, U, axis):
    """Symmetric tridiagonal Toeplitz (diag c0, off-diag c1) applied along an axis."""
    V = c0 * U
    if axis == 0:
        V[1:] += c1 * U[:-1]; V[:-1] += c1 * U[1:]
    else:
        V[:, 1:] += c1 * U[:, :-1]; V[:, :-1] += c1 * U[:, 1:]
    return V


class DenseOps:
    def __init__(self, P):
        self.P = P
        self.Ax, self.Ay = SymToeplitz(P.ax).dense(), SymToeplitz(P.ay).dense()
        self.Bx, self.By = SymToeplitz(P.bx).dense(), SymToeplitz(P.by).dense()

    def A(self, U):
        return self.Ax @ U @ self.Ay

    def Lam(self, U):
        return self.Bx @ U @ self.Ay + self.Ax @ U @ self.By

    def factor(self, c):
        lx, ly = lu_factor(self.Ax - c * self.Bx), lu_factor(self.Ay - c * self.By)
        return lambda R, guess=None: (lu_solve(ly, lu_solve(lx, R).T).T, 0)


class FFTOps:
    def __init__(self, P, tol=1e-12, precond='tau'):
        self.P, self.tol, self.precond = P, tol, precond
        self.Bx, self.By = SymToeplitz(P.bx), SymToeplitz(P.by)
        self.iters = []

    def A(self, U):
        P = self.P
        return _tri(P.ay[0], P.ay[1], _tri(P.ax[0], P.ax[1], U, 0), 1)

    def Lam(self, U):
        P = self.P
        BU = self.Bx.matmat(U)
        UB = self.By.rmat(U)
        return _tri(P.ay[0], P.ay[1], BU, 1) + _tri(P.ax[0], P.ax[1], UB, 0)

    def factor(self, c):
        P = self.P
        Tx, Ty = SymToeplitz(P.ax - c * P.bx), SymToeplitz(P.ay - c * P.by)
        if self.precond == 'gs':                       # direct: Gohberg-Semencul, no iteration
            ix, iy = GSInverse(Tx), GSInverse(Ty)

            def solve_gs(R, guess=None):
                Xt = ix(np.ascontiguousarray(R.T))    # X^T = R^T Tx^{-1}
                return iy(np.ascontiguousarray(Xt.T)), 0   # Z = X Ty^{-1}
            return solve_gs
        ex, ey = (Tx.tau(), Ty.tau()) if self.precond == 'tau' else (Tx.strang(), Ty.strang())

        def solve(R, guess=None):
            # Tx X = R, then Z Ty = X;  warm start from the previous step's solution Z0: X0 = Z0 Ty
            # rows layout: X^T Tx = R^T, then Z Ty = X
            gx = np.zeros_like(R) if guess is None else Ty.rmat(guess)
            gz = np.zeros_like(R) if guess is None else guess
            Xt, i1 = cocg(Tx, np.ascontiguousarray(R.T), np.ascontiguousarray(gx.T), ex, self.tol)
            Z, i2 = cocg(Ty, np.ascontiguousarray(Xt.T), gz.copy(), ey, self.tol)
            self.iters.append((i1, i2))
            return Z, i1 + i2
        return solve


# ---------------------------------------------------------------- time stepping
def A_full(P, Gf):
    """Compact operator Ax (x) Ay applied to a grid function given on ALL nodes, boundary
    included (shape (Mx+2, My+2)); returns interior values. The source f does not vanish on
    the boundary (its fractional-Laplacian part does not), so the compact scheme needs
    those boundary values: dropping them leaves an O(1) truncation error next to the boundary."""
    X = P.ax[0] * Gf[1:-1] + P.ax[1] * (Gf[:-2] + Gf[2:])
    return P.ay[0] * X[:, 1:-1] + P.ay[1] * (X[:, :-2] + X[:, 2:])


def run(P, u0, f, T, K, theta=0.0, method='adi-fft', keep=None, callback=None):
    """Integrate to T with K steps. f(t) -> source on the FULL grid, boundary nodes included
    (shape (Mx+2, My+2)), or None.
    keep: callable(n, t, U) evaluated each step (e.g. error), returns list of results.
    Returns (U_final, list of keep values, wall time, stats)."""
    tau = T / K
    C = P.C
    ops = DenseOps(P) if method in ('adi-lu', 'direct') else FFTOps(P, precond={'adi-fft': 'gs', 'adi-pcg': 'tau', 'adi-pcg-strang': 'strang'}[method])
    AF = (lambda t: 0) if f is None else (lambda t: A_full(P, f(t)))
    t0 = time.perf_counter()
    out = []
    U0 = u0.astype(complex)
    if keep: out.append(keep(0, 0.0, U0))

    # first step: linearized backward Euler, ADI-factored  (A - tau C Lam + tau^2 C^2 BxBy) psi = rhs
    solve1 = ops.factor(tau * C)
    rhs1 = C * ops.Lam(U0) + ops.A(P.N(U0)) + AF(tau)
    psi, _ = solve1(rhs1)
    if method == 'direct':   # non-split first step
        psi = _direct_solve(ops, tau * C, rhs1, solve1, psi)
    U1 = U0 + tau * psi
    if keep: out.append(keep(1, tau, U1))
    Uprev, Ucur = U0, U1

    w0 = (3 - 2 * theta) / 2
    c1 = tau * (1 - theta) / w0 * C
    solve = ops.factor(c1)
    psi_prev = psi
    gm = 0
    for n in range(1, K):
        tn, tn1 = n * tau, (n + 1) * tau
        ut = 2 * Ucur - Uprev
        uh = ((2 - 2 * theta) * Ucur - (1 - 2 * theta) / 2 * Uprev) / w0
        R = (C * theta * ops.Lam(Ucur) + C * (1 - theta) * ops.Lam(uh)
             + ops.A((1 - theta) * P.N(ut) + theta * P.N(Ucur))
             + (1 - theta) * AF(tn1) + theta * AF(tn))
        psi, _ = solve(R, psi_prev)
        if method == 'direct':
            psi = _direct_solve(ops, c1, R, solve, psi)
            gm += 1
        psi_prev = psi
        Uprev, Ucur = Ucur, uh + tau / w0 * psi
        if keep: out.append(keep(n + 1, tn1, Ucur))
        if callback: callback(n + 1, tn1, Ucur)
    wall = time.perf_counter() - t0
    stats = {}
    if isinstance(ops, FFTOps) and ops.iters:
        it = np.array(ops.iters)
        stats['cocg_iters_mean'] = it.mean(axis=0).tolist()
        stats['cocg_iters_max'] = it.max(axis=0).tolist()
    return Ucur, out, wall, stats


def _direct_solve(ops, c, R, pre_solve, guess):
    """Non-split compact step: (A - c Lam) psi = R, by GMRES with the ADI factors as preconditioner."""
    Mx, My = R.shape
    n = Mx * My
    op = LinearOperator((n, n), dtype=complex,
                        matvec=lambda v: (ops.A(v.reshape(Mx, My)) - c * ops.Lam(v.reshape(Mx, My))).ravel())
    pre = LinearOperator((n, n), dtype=complex, matvec=lambda v: pre_solve(v.reshape(Mx, My))[0].ravel())
    sol, info = gmres(op, R.ravel(), x0=guess.ravel(), M=pre, rtol=1e-12, atol=0, restart=50, maxiter=200)
    assert info == 0, 'GMRES did not converge'
    return sol.reshape(Mx, My)
