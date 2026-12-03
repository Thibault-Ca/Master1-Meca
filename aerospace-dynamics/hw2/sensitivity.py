"""Sensitivity of the Part 2 stability derivatives and eigenvalues to
(a) the finite-difference steps and (b) the rotor-table interpolation method."""
import numpy as np

import model as m
import stability as st

SPEEDS = (5.0, 30.0, 60.0, 95.0)
KEYS = ("Xu", "Xw", "Zu", "Zw", "Mu", "Mw", "Xq", "Zq", "Mq")


def run(h, hq):
    out = {}
    for V in SPEEDS:
        D = st.derivatives(V, st.trim_schedule([V])[0], h=h, hq=hq)
        lam = np.linalg.eigvals(st.A_matrix(D))
        out[V] = (np.array([D[k] for k in KEYS]), lam[np.argsort(lam.real)])
    return out


def report(name, ref, new):
    print(f"\n== {name} (max relative change of each derivative vs reference, eigenvalues) ==")
    for V in SPEEDS:
        dref, lref = ref[V]
        d, lam = new[V]
        rel = np.abs(d - dref) / np.maximum(np.abs(dref), 1e-3 * np.abs(dref).max())
        worst = KEYS[int(np.argmax(rel))]
        dl = np.max(np.abs(lam - lref))
        print(f"V={V:4.0f}: max |dD|/|D| = {rel.max():6.1%} ({worst})  max|dlambda| = {dl:.4f}  "
              f"lambda = {np.round(lam, 3)}")


if __name__ == "__main__":
    np.set_printoptions(suppress=True)
    ref = run(0.5, 0.02)
    for h, hq in ((0.1, 0.005), (0.25, 0.01), (1.0, 0.05), (2.0, 0.1)):
        report(f"steps h={h} m/s, hq={hq} rad/s", ref, run(h, hq))
    m._rotor = m._load_rotor("cubic")           # trims are recomputed with the cubic table too
    report("cubic rotor interpolation (h=0.5)", ref, run(0.5, 0.02))
    cub = run(0.5, 0.02)
    report("cubic, h=2 vs cubic, h=0.5", cub, run(2.0, 0.1))
