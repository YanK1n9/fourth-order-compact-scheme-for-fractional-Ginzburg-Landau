"""Manufactured solution u = (1-x^2)^px (1-y^2)^py e^{it} on (-1,1)^2 and its source term.

The Riesz derivative of (1-x^2)_+^p is known in closed form (Dyda 2012):
    d^mu/d|x|^mu (1-x^2)_+^p = -2^mu G(mu/2+1/2) G(p+1) / (G(1/2) G(p+1-mu/2))
                                 * 2F1(mu/2+1/2, mu/2-p; 1/2; x^2),   |x| <= 1.
Regularity note: extended by zero, (1-x^2)_+^p has a jump in its (p+1)-th derivative at
x = +-1, so the fourth-order compact operator only reaches order ~ min(4, p + 1/2 - mu)
there; p = 8 is smooth enough for clean fourth order, p = 4 (the manuscript's choice) is not.
"""
import numpy as np
from scipy.special import gamma as G, hyp2f1


def riesz_bump(x, mu, p):
    s = mu / 2
    c = 2 ** mu * G(s + 0.5) * G(p + 1) / (G(0.5) * G(p + 1 - s))
    return -c * hyp2f1(s + 0.5, s - p, 0.5, np.minimum(x ** 2, 1.0))


def make(P, px=8, py=8):
    """Returns (exact(t) on interior nodes, f(t) on all nodes incl. boundary)."""
    xi, yi = P.x, P.y
    xf = np.concatenate([[xi[0] - P.hx], xi, [xi[-1] + P.hx]])
    yf = np.concatenate([[yi[0] - P.hy], yi, [yi[-1] + P.hy]])
    phx, phy = (1 - xf ** 2) ** px, (1 - yf ** 2) ** py
    rx, ry = riesz_bump(xf, P.alpha, px), riesz_bump(yf, P.beta, py)
    space = np.outer(phx, phy)
    lap = np.outer(rx, phy) + np.outer(phx, ry)

    def exact(t):
        return space[1:-1, 1:-1] * np.exp(1j * t)

    def f(t):
        e = np.exp(1j * t)
        u = space * e
        return 1j * u - P.C * lap * e + P.D * np.abs(u) ** 2 * u - P.gam * u

    return exact, f
