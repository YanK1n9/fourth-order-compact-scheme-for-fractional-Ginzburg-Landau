"""Numerical experiments for the compact BDF2-theta ADI scheme (see fgl_fast.py).

    python experiments.py space      # spatial order (tau tiny), incl. the regularity check p = 4 vs 8
    python experiments.py time       # temporal order (h fixed)
    python experiments.py theta      # sensitivity to theta
    python experiments.py cpu        # direct vs ADI-LU vs ADI-FFT timings
    python experiments.py pattern    # dynamics for several fractional orders (no exact solution)
    python experiments.py all

Tables go to results/<name>.md, figures to results/<name>.png.
"""
import json
import io
import os
import sys
import time

import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

from fgl_fast import Problem, run
import manufactured as mf

sys.stdout.reconfigure(encoding='utf-8')
OUT = os.path.join(os.path.dirname(os.path.abspath(__file__)), 'results')
os.makedirs(OUT, exist_ok=True)


def l2(P, V):
    return np.sqrt(P.hx * P.hy) * np.linalg.norm(V)


def solve_mms(alpha, beta, n, K, theta=0.0, method='adi-fft', px=8, py=9, T=1.0):
    """Returns (max_n ||e^n||, ||e^K||, U_K, wall, stats) for the manufactured solution."""
    P = Problem(alpha, beta, n)
    ex, f = mf.make(P, px, py)
    U, errs, wall, st = run(P, ex(0), f, T, K, theta=theta, method=method,
                            keep=lambda k, t, U: l2(P, U - ex(t)))
    return max(errs), errs[-1], U, wall, st, P


def order(a, b, ratio=2):
    return np.log(a / b) / np.log(ratio)


class Table:
    def __init__(self, name, header):
        self.name, self.lines = name, ['| ' + ' | '.join(header) + ' |', '|' + '---|' * len(header)]
        print(f'\n## {name}\n' + '\n'.join(self.lines), flush=True)

    def row(self, *cells):
        line = '| ' + ' | '.join(str(c) for c in cells) + ' |'
        self.lines.append(line)
        print(line, flush=True)

    def save(self, note=''):
        with open(os.path.join(OUT, self.name + '.md'), 'w', encoding='utf-8') as fh:
            fh.write(f'# {self.name}\n\n{note}\n\n' + '\n'.join(self.lines) + '\n')


# ------------------------------------------------------------------ spatial order
def exp_space():
    ns = [8, 16, 32, 64, 128]
    Kof = lambda n: 4000 if n <= 64 else 16000   # temporal error well below the spatial error
    cases = [(1.2, 1.8), (1.5, 1.5), (1.8, 1.2)]
    tb = Table('space_order', ['(α, β)', 'p_x, p_y', 'h', 'max L² error', 'order'])
    fig, ax = plt.subplots(figsize=(5, 4))
    for (a, b), (px, py) in [(c, (8, 9)) for c in cases] + [((1.5, 1.5), (4, 4))]:
        errs = []
        for n in ns:
            e = solve_mms(a, b, n, Kof(n), px=px, py=py)[0]
            tb.row(f'({a}, {b})', f'{px}, {py}', f'1/{n // 2}', f'{e:.3e}', f'{order(errs[-1], e):.2f}' if errs else '')
            errs.append(e)
        ax.loglog(2 / np.array(ns), errs, 'o-' if px == 8 else 's--',
                  label=f'α={a}, β={b}' + ('' if px == 8 else ', p=4 (low regularity)'))
    hs = 2 / np.array(ns)   # n intervals on (-1, 1)
    ax.loglog(hs, 2 * errs[0] * (hs / hs[0]) ** 4, 'k:', label='slope 4')
    ax.set_xlabel('h'); ax.set_ylabel('max discrete L² error'); ax.legend(fontsize=7)
    ax.grid(True, which='both', alpha=.3); fig.tight_layout(); fig.savefig(os.path.join(OUT, 'space_order.png'), dpi=150)
    tb.save('tau = 1/4000 (h <= 1/32) and 1/16000 (h = 1/64), theta = 0, '
            'u = (1-x^2)^px (1-y^2)^py e^(it). p = 4 is the manuscript\'s test function: its zero '
            'extension is less smooth at x, y = ±1 (the local truncation error there is only about '
            'third order), but the global error still shows fourth order on these grids.')


# ------------------------------------------------------------------ temporal order
def exp_time():
    n = 128
    Ks = [10, 20, 40, 80, 160, 320]
    tb = Table('time_order', ['(α, β)', 'τ', 'max L² error', 'order', '‖U_τ(T) − U_τ/2(T)‖', 'order'])
    fig, ax = plt.subplots(figsize=(5, 4))
    for a, b in [(1.2, 1.8), (1.5, 1.5)]:
        res = [solve_mms(a, b, n, K) for K in Ks + [Ks[-1] * 2]]
        emax = [r[0] for r in res[:-1]]
        diffs = [l2(res[i][5], res[i][2] - res[i + 1][2]) for i in range(len(Ks))]
        for i, K in enumerate(Ks):
            tb.row(f'({a}, {b})', f'1/{K}', f'{emax[i]:.3e}', f'{order(emax[i-1], emax[i]):.2f}' if i else '',
                   f'{diffs[i]:.3e}', f'{order(diffs[i-1], diffs[i]):.2f}' if i else '')
        ax.loglog(1 / np.array(Ks), emax, 'o-', label=f'error, α={a}, β={b}')
        ax.loglog(1 / np.array(Ks), diffs, 's--', label=f'‖U_τ−U_τ/2‖, α={a}, β={b}')
    ts = 1 / np.array(Ks)
    ax.loglog(ts, 2 * emax[0] * (ts / ts[0]) ** 2, 'k:', label='slope 2')
    ax.set_xlabel('τ'); ax.set_ylabel('L² error'); ax.legend(fontsize=7)
    ax.grid(True, which='both', alpha=.3); fig.tight_layout(); fig.savefig(os.path.join(OUT, 'time_order.png'), dpi=150)
    tb.save(f'h = 1/{n // 2}, theta = 0, u = (1-x^2)^8 (1-y^2)^9 e^(it). The last two columns compare the '
            'solutions at T = 1 for tau and tau/2 (spatial error cancels), the clean measure of the temporal order.')


# ------------------------------------------------------------------ theta sensitivity
def exp_theta():
    n = 128
    Ks = [10, 20, 40, 80, 160]
    thetas = [0.0, 0.1, 0.25, 0.4, 0.5]
    tb = Table('theta', ['θ', 'τ', 'max L² error', 'order', 'L² error at T', 'order'])
    fig, ax = plt.subplots(figsize=(5, 4))
    for th in thetas:
        r = [solve_mms(1.5, 1.5, n, K, theta=th) for K in Ks]
        em, eT = [x[0] for x in r], [x[1] for x in r]
        for i, K in enumerate(Ks):
            tb.row(th, f'1/{K}', f'{em[i]:.3e}', f'{order(em[i-1], em[i]):.2f}' if i else '',
                   f'{eT[i]:.3e}', f'{order(eT[i-1], eT[i]):.2f}' if i else '')
        ax.loglog(1 / np.array(Ks), em, 'o-', label=f'θ = {th}')
    ax.set_xlabel('τ'); ax.set_ylabel('max L² error'); ax.legend(fontsize=7)
    ax.grid(True, which='both', alpha=.3); fig.tight_layout(); fig.savefig(os.path.join(OUT, 'theta.png'), dpi=150)
    tb.save(f'h = 1/{n // 2}, alpha = beta = 1.5, u = (1-x^2)^8 (1-y^2)^9 e^(it).')


# ------------------------------------------------------------------ CPU comparison
def exp_cpu():
    import fgl_fast
    K = 10
    thr = fgl_fast.WORKERS
    ns = [64, 128, 256, 512, 1024, 2048, 4096]
    limits = {'direct': 256, 'adi-lu': 4096, 'adi-pcg': 2048, 'adi-fft': 4096}
    tb = Table(f'cpu_threads{thr}', ['h', 'M (unknowns per direction)', 'method', 'time / step (s)', 'total (s)',
                       'COCG iterations (x, y)', '‖U − U_LU‖'])
    rows = {}
    for n in ns:
        sols = {}
        for m in ['direct', 'adi-lu', 'adi-pcg', 'adi-fft']:
            if n > limits[m]:
                continue
            _, _, U, wall, st, P = solve_mms(1.5, 1.5, n, K, method=m)
            sols[m] = U
            it = st.get('cocg_iters_mean')
            diff = f'{l2(P, U - sols["adi-lu"]):.1e}' if m.startswith('adi-') and m != 'adi-lu' and 'adi-lu' in sols else ''
            tb.row(f'1/{n // 2}', n - 1, m, f'{wall / K:.3g}', f'{wall:.3g}',
                   f'{it[0]:.1f}, {it[1]:.1f}' if it else '', diff)
            rows.setdefault(m, []).append((n, wall / K))
    fig, ax = plt.subplots(figsize=(5, 4))
    for m, v in rows.items():
        v = np.array(v); ax.loglog(v[:, 0] - 1, v[:, 1], 'o-', label=m)
    M = np.array(ns) - 1.0
    ax.loglog(M, rows['adi-fft'][0][1] * (M / M[0]) ** 2 * np.log(M) / np.log(M[0]), 'k:', label='O(M² log M)')
    ax.loglog(M, rows['adi-lu'][0][1] * (M / M[0]) ** 3, 'k--', label='O(M³)')
    ax.set_xlabel('M'); ax.set_ylabel('seconds per time step'); ax.legend(fontsize=7)
    ax.set_title(f'{thr} thread(s)')
    ax.grid(True, which='both', alpha=.3); fig.tight_layout(); fig.savefig(os.path.join(OUT, f'cpu_threads{thr}.png'), dpi=150)
    tb.save(f'{K} time steps, tau = 1/{K}, alpha = beta = 1.5, {thr} thread(s) for BLAS and FFT. '
            'direct = non-split compact scheme solved by ADI-preconditioned GMRES; '
            'adi-lu = multistep compact ADI with dense LU and dense matrix products, O(M^3) per step; '
            'adi-pcg = the same ADI scheme, FFT Toeplitz products, 1D systems by tau(DST)-preconditioned '
            'COCG (tolerance 1e-12, warm start); adi-fft = FFT Toeplitz products, 1D systems solved '
            'directly by the Gohberg-Semencul formula (Levinson once, 6 FFTs per solve), O(M^2 log M) '
            'per step. Timings include setup. Absolute times are machine dependent.')


# ------------------------------------------------------------------ dynamics
def exp_pattern():
    """Benjamin-Feir unstable regime: u_t = (1 + 2i) D^a u + u - (1 - 1.2i)|u|^2 u, f = 0,
    on (-L, L)^2, small random initial data; the same seed for every alpha."""
    L, n, T, K = 50.0, 256, 60.0, 1200
    alphas = [1.2, 1.5, 1.8, 2.0]
    snaps_t = [20.0, 40.0, 60.0]
    rng = np.random.default_rng(0)
    u0 = 0.05 * (rng.standard_normal((n - 1, n - 1)) + 1j * rng.standard_normal((n - 1, n - 1)))
    fig, axes = plt.subplots(len(alphas), len(snaps_t), figsize=(3 * len(snaps_t), 3 * len(alphas)))
    info = {}
    for i, a in enumerate(alphas):
        P = Problem(a, a, n, box=(-L, L, -L, L), nu=1, eta=2, kappa=1, zeta=-1.2, gam=1)
        snaps = {}
        idx = {round(t / (T / K)): t for t in snaps_t}

        def cb(k, t, U):
            if k in idx:
                snaps[idx[k]] = np.abs(U).copy()
        U, out, wall, st = run(P, u0, None, T, K, theta=0.0, method='adi-fft', callback=cb,
                               keep=lambda k, t, U: l2(P, U) ** 2)
        info[a] = {'wall_s': round(wall, 1), **st}
        print(f'alpha={a}: {wall:.1f}s {st}', flush=True)
        for j, t in enumerate(snaps_t):
            ax = axes[i, j]
            im = ax.imshow(snaps[t].T, origin='lower', extent=[-L, L, -L, L], cmap='magma', vmin=0, vmax=1.2)
            ax.set_xticks([]); ax.set_yticks([])
            if i == 0: ax.set_title(f't = {t:g}')
            if j == 0: ax.set_ylabel(f'α = β = {a}')
        np.save(os.path.join(OUT, f'pattern_mass_alpha{a}.npy'), np.array(out))
    fig.colorbar(im, ax=axes, shrink=0.6, label='|u|')
    fig.savefig(os.path.join(OUT, 'pattern.png'), dpi=130, bbox_inches='tight')
    with open(os.path.join(OUT, 'pattern.json'), 'w') as fh:
        json.dump({'L': L, 'n': n, 'T': T, 'K': K, 'runs': info}, fh, indent=1)


EXPS = {'space': exp_space, 'time': exp_time, 'theta': exp_theta, 'cpu': exp_cpu, 'pattern': exp_pattern}

if __name__ == '__main__':
    names = sys.argv[1:] or ['all']
    for nm in (EXPS if names == ['all'] else names):
        t0 = time.perf_counter()
        EXPS[nm]()
        print(f'[{nm}] done in {time.perf_counter() - t0:.0f}s', flush=True)
