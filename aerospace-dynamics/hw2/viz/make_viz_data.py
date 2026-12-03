"""Export the HW2 results to viz/data.json for the interactive explainer (index.html).

Run from aerospace-dynamics/hw2 after trim.py and stability.py:  python3 viz/make_viz_data.py
"""
import json
import sys
from pathlib import Path

import numpy as np
from scipy.integrate import solve_ivp

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import model as m          # noqa: E402
import response as rsp     # noqa: E402
import stability as st     # noqa: E402

d2r = m.d2r
r4 = lambda a: np.round(np.asarray(a, float), 4)
nan2none = lambda a: [None if not np.isfinite(x) else float(x) for x in np.ravel(r4(a))]

# ---------------------------------------------------------------- Part 1: trim map
t = np.load("trim_map.npz")
rotor_share = np.full(t["alpha"].shape, np.nan)
for i, mu in enumerate(t["mu"]):
    for j, tn in enumerate(t["th_n"]):
        al = t["alpha"][i, j]
        if np.isfinite(al):
            V = mu * m.OR
            L = m.loads(V * np.cos(al), V * np.sin(al), 0.0, tn, t["theta0"][i, j], t["de"][i, j])
            rotor_share[i, j] = (L["Xr"] * np.sin(al) - L["Zr"] * np.cos(al)) / m.W  # earth-vertical part of rotor force
part1 = {"mu": nan2none(t["mu"]), "th_n": nan2none(t["th_n"] / d2r), "shape": list(t["alpha"].shape),
         **{k: nan2none(t[k] / d2r) for k in ("alpha", "de", "theta0", "theta1s")},
         "P_ratio": nan2none(t["P_ratio"]), "rotor_share": nan2none(rotor_share),
         "thrust_W": nan2none(2 * t["CT"] / m.CW)}

# ---------------------------------------------------- Part 2: eigenvalues + eigenvectors
s = np.load("stability.npz")
modes = []
for V, xt in zip(s["V"], s["trim"]):
    D = st.derivatives(V, xt)
    lam, vec = np.linalg.eig(st.A_matrix(D))
    entries = []
    for k in np.argsort(lam.real):
        if lam[k].imag < -1e-9:
            continue                                   # keep one of each conjugate pair
        entries.append({"re": float(lam[k].real), "im": float(abs(lam[k].imag)),
                        "v": [[float(z.real), float(z.imag)] for z in vec[:, k]]})
    modes.append({"V": float(V), "th_n": float(st.th_nac(V) / d2r), "alpha": float(xt[0] / d2r),
                  "u0": float(D["u0"]), "w0": float(D["w0"]), "modes": entries})

# ---------------------------------------------------------- Part 3: step responses
part3 = {}
for V, tf in rsp.SPEEDS.items():
    xt = st.trim_schedule([V])[0]
    D = st.derivatives(V, xt)
    A, B = st.A_matrix(D), rsp.B_matrix(V, xt, D)
    for j, (ctrl, amp) in enumerate(rsp.STEPS.items()):
        tt = np.linspace(0, tf, 241)
        sol = solve_ivp(lambda _, x: A @ x + B[:, j] * amp, (0, tf), np.zeros(4), t_eval=tt,
                        rtol=1e-8, atol=1e-10)
        Y = rsp.outputs(sol.y, D)
        gam = list(Y.values())[4] * d2r
        h = np.concatenate([[0], np.cumsum(0.5 * (gam[1:] + gam[:-1]) * np.diff(tt))]) * V  # altitude change
        part3[f"{int(V)}_{ctrl}"] = {"t": nan2none(tt), "du": nan2none(sol.y[0]),
                                      "alpha": nan2none(list(Y.values())[1]), "q": nan2none(list(Y.values())[2]),
                                      "theta": nan2none(list(Y.values())[3]), "gamma": nan2none(list(Y.values())[4]),
                                      "h": nan2none(h), "th_n": float(st.th_nac(V) / d2r),
                                      "alpha0": float(xt[0] / d2r)}

out = Path(__file__).parent / "data.json"
out.write_text(json.dumps({"part1": part1, "part2": modes, "part3": part3}, separators=(",", ":")))
print(out, out.stat().st_size // 1024, "KB")
