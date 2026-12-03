"""Part 3 (bonus): linear time response to control steps at 5, 60 and 95 m/s.

x = [du, dw, q, dtheta], c = [de, theta0, theta_nac];  E dx/dt = K x + G c  ->  dx/dt = A x + B c.
B is obtained by central finite differences of model.loads with respect to each control at the trim
(the nacelle step also moves the hub, the nacelle CG and the total CG; the inertia change is neglected).
"""
import matplotlib.pyplot as plt
import numpy as np
from scipy.integrate import solve_ivp

import model as m
import stability as st

d2r = m.d2r
SPEEDS = {5.0: 15.0, 60.0: 120.0, 95.0: 80.0}          # speed -> simulated duration [s]
STEPS = {"de": -1 * d2r, "theta0": 1 * d2r, "theta_nac": 5 * d2r}
LABELS = {"de": r"$\delta_e=-1°$ (stick aft)", "theta0": r"$\theta_0=+1°$",
          "theta_nac": r"$\theta_{nac}=+5°$ (nacelles tilted aft/up)"}


def B_matrix(V, xt, D, h=0.1 * d2r):
    al, de, th0 = xt
    tn = st.th_nac(V)
    u0, w0 = V * np.cos(al), V * np.sin(al)

    def F(dde=0.0, dth0=0.0, dtn=0.0):
        L = m.loads(u0, w0, 0.0, tn + dtn, th0 + dth0, de + dde)
        return np.array([L["X"], L["Z"], L["M"]])

    G = np.column_stack([(F(**{k: h}) - F(**{k: -h})) / (2 * h) for k in ("dde", "dth0", "dtn")])
    return np.linalg.solve(st.E_matrix(D), np.vstack([G, np.zeros(3)]))


def outputs(x, D):
    du, dw, q, th = x
    V2 = D["u0"]**2 + D["w0"]**2
    alpha = (D["u0"] * dw - D["w0"] * du) / V2             # linearised angle-of-attack change
    return {"du [m/s]": du, r"$\Delta\alpha$ [deg]": alpha / d2r, "q [deg/s]": q / d2r,
            r"$\Delta\theta$ [deg]": th / d2r, r"$\Delta\gamma$ [deg]": (th - alpha) / d2r}


if __name__ == "__main__":
    sys = {}
    for V in SPEEDS:
        xt = st.trim_schedule([V])[0]
        D = st.derivatives(V, xt)
        sys[V] = (st.A_matrix(D), B_matrix(V, xt, D), D)
        print(f"V={V:.0f} m/s  B (columns de, theta0, theta_nac) =\n{np.round(sys[V][1], 4)}")

    for j, (ctrl, amp) in enumerate(STEPS.items()):
        fig, axs = plt.subplots(5, 3, figsize=(12, 11), sharex="col", constrained_layout=True)
        for c, (V, tf) in enumerate(SPEEDS.items()):
            A, B, D = sys[V]
            sol = solve_ivp(lambda t, x: A @ x + B[:, j] * amp, (0, tf), np.zeros(4),
                            max_step=tf / 600, rtol=1e-8, atol=1e-10)
            Y = outputs(sol.y, D)
            stable = np.all(np.linalg.eigvals(A).real < 0)
            ss = outputs(-np.linalg.solve(A, B[:, j] * amp), D) if stable else None
            if V == 95.0:   # self-check: 80 s is > 12 half-lives of the slowest mode, must sit at steady state
                assert np.allclose(sol.y[:, -1], -np.linalg.solve(A, B[:, j] * amp), rtol=0.03, atol=1e-3)
            for r, (name, y) in enumerate(Y.items()):
                ax = axs[r, c]
                ax.plot(sol.t, y)
                if ss is not None:
                    ax.axhline(ss[name], color="k", ls=":", lw=0.8)
                ax.grid(alpha=0.3)
                if c == 0:
                    ax.set_ylabel(name)
            axs[0, c].set_title(f"V = {V:.0f} m/s, $\\theta_{{nac}}$ = {st.th_nac(V)/d2r:.0f}°"
                                + ("" if stable else " (unstable)"))
            axs[-1, c].set_xlabel("t [s]")
            print(f"{ctrl:9s} V={V:3.0f}: " + ("steady state " + ", ".join(
                f"{k.split()[0]}={v:.3g}" for k, v in ss.items()) if stable else
                "unstable; values at t_end " + ", ".join(f"{k.split()[0]}={v[-1]:.3g}" for k, v in Y.items())))
        fig.suptitle(f"Response to a step {LABELS[ctrl]} (dotted: linear steady state)")
        fig.savefig(f"fig_step_{ctrl}.png", dpi=130)
