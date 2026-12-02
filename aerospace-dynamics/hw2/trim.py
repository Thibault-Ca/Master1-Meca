"""Part 1: level-flight trim of the XV-15 over (mu, theta_nac).

Unknowns: fuselage angle of attack alpha (= pitch attitude in level flight),
stabilator deflection de (which also sets theta_1s), collective theta0.
Equations: non-dimensional X, Z force and pitching-moment balance about the CG.
"""
import numpy as np
from scipy.optimize import least_squares

import model as m

d2r = m.d2r
TOL = 1e-4 * m.CW          # residual tolerance on the coefficients


def residuals(x, V, th_n):
    al, de, th0 = x
    L = m.loads(V * np.cos(al), V * np.sin(al), 0.0, th_n, th0, de)
    return np.array([(L["X"] - m.W * np.sin(al)) / m.F_ref,
                     (L["Z"] + m.W * np.cos(al)) / m.F_ref,
                     L["M"] / m.M_ref])


def bounds(th_n):
    # keep the rotor angle of attack alpha_r = th_n + alpha inside the data (|alpha_r| <= 95 deg)
    lo = [max(-30 * d2r, -95 * d2r - th_n), m.de_min, 0.0]
    hi = [min(30 * d2r, 95 * d2r - th_n), m.de_max, 28 * d2r]
    return np.array(lo), np.array(hi)


def solve(V, th_n, guesses):
    lo, hi = bounds(th_n)
    best = None
    for x0 in guesses:
        if x0 is None:
            continue
        x0 = np.clip(x0, lo + 1e-9, hi - 1e-9)
        sol = least_squares(residuals, x0, bounds=(lo, hi), args=(V, th_n),
                            x_scale=[0.1, 0.1, 0.1], xtol=1e-12, ftol=1e-12, gtol=1e-12)
        if best is None or sol.cost < best.cost:
            best = sol
        if np.max(np.abs(sol.fun)) < TOL:
            return sol.x, True
    return best.x, False


def default_guesses(th_n):
    return [np.array([a, d, t]) * d2r
            for a in (0, 5, -5, 90 - th_n / d2r, 15, -15)
            for d, t in ((0, 5), (-5, 15), (5, 10))]


def trim_map(mus, th_ns):
    shape = (len(mus), len(th_ns))
    out = {k: np.full(shape, np.nan) for k in
           ("alpha", "de", "theta0", "theta1s", "P_ratio", "alpha_r", "alpha_t", "CT")}
    for j, th_n in enumerate(th_ns):
        prev = None
        for i, mu in enumerate(mus):
            V = mu * m.OR
            neigh = None if j == 0 or np.isnan(out["alpha"][i, j - 1]) else \
                np.array([out["alpha"][i, j - 1], out["de"][i, j - 1], out["theta0"][i, j - 1]])
            x, ok = solve(V, th_n, [prev, neigh] + default_guesses(th_n))
            if not ok:
                continue
            prev = x
            al, de, th0 = x
            L = m.loads(V * np.cos(al), V * np.sin(al), 0.0, th_n, th0, de)
            for k, v in (("alpha", al), ("de", de), ("theta0", th0),
                         ("theta1s", m.theta1s(de, V)), ("P_ratio", L["P"] / m.P_max),
                         ("alpha_r", L["alpha_r"]), ("alpha_t", L["alpha_t"]), ("CT", L["CT"])):
                out[k][i, j] = v
    return out


if __name__ == "__main__":
    import sys
    n_mu, n_th = (26, 37) if "--fine" not in sys.argv else (51, 91)
    mus = np.linspace(0, 0.5, n_mu)
    th_ns = np.linspace(0, 90, n_th) * d2r
    res = trim_map(mus, th_ns)
    np.savez("trim_map.npz", mu=mus, th_n=th_ns, **res)
    print("trimmable points:", np.isfinite(res["alpha"]).sum(), "/", res["alpha"].size)
