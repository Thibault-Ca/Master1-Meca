# HW2 — Sensitivity study and Part 3: detailed work log

The final write-up is Section 2.6 and Section 3 of `report.tex` / `report.pdf`. Run it with:

```
python3 sensitivity.py
python3 response.py
```

Each takes a few seconds.

---

## Step 1 — Sensitivity of the derivatives (`sensitivity.py`)

**Goal.** Check that the Part 2 derivatives, and above all the eigenvalues, do not depend on two numerical
choices:
* the finite-difference steps;
* the linear interpolation of the rotor table.

**Model change.** `model._load_rotor` gained a `method` argument (default `"linear"`, so all previous results are
unchanged). The script swaps in a cubic table with `m._rotor = m._load_rotor("cubic")`, and all trims are
recomputed with it.

**Test matrix.** At V = 5, 30, 60 and 95 m/s, compared with the reference (h = 0.5 m/s, h_q = 0.02 rad/s, linear
table):
* h = 0.1 / 0.25 / 1 / 2 m/s, with h_q = 0.005 / 0.01 / 0.05 / 0.1 rad/s;
* the cubic table;
* the cubic table with h = 2, to check that the step and the interpolation do not interact.

**Results** (largest eigenvalue change, 1/s):

| variation | 5 m/s | 30 m/s | 60 m/s | 95 m/s |
|---|---|---|---|---|
| h = 0.1 | 0.008 | 0.0002 | <1e-4 | <1e-4 |
| h = 0.25 | 0.003 | 0.0001 | <1e-4 | <1e-4 |
| h = 1 | 0.001 | 0.0005 | 0.001 | 0.0001 |
| h = 2 | 0.018 | 0.0008 | 0.031 | 0.003 |
| cubic | 0.007 | 0.009 | 0.076 | 0.012 |

**Large relative changes in derivatives.** The script reported 22–38% changes in hover $X_w$ and $M_w$, and 59%
in $Z_u$ at 60 m/s. I printed the actual values before interpreting them:
* hover: $X_w$ ≈ −64 to −82 next to $Z_w$ = −1389, and $M_w$ ≈ −157 to −252 next to $M_q$ = −14 900;
* 60 m/s: $Z_u$ goes from +3.3 (linear) to −17.7 (cubic), next to $Z_w$ = −4542.

These are derivatives close to zero, so a large relative change is a small absolute one, with no effect on the
dynamics.

**Conclusion.**
* Steps between 0.1 and 1 m/s give converged eigenvalues (to better than 0.01).
* h = 2 m/s is too coarse at 5 m/s, because the w step changes α by 22°.
* The interpolation method has the largest effect, up to 2% on the 60 m/s short period. No mode changes type or
  stability.
* The remaining uncertainty comes from the coarse table (5 m/s, 15° steps).

---

## Step 2 — Part 3: B matrix (`response.py`)

* **Refactor.** The mass matrix E was moved out of `A_matrix` into `stability.E_matrix`, so that A and B use the
  same one. This is a pure refactor: A is unchanged.
* **Control derivatives.** Central finite differences of `model.loads` with respect to δe, θ0 and θnac, with
  steps of 0.1°. Then $B = E^{-1}[G; 0]$.
  * The δe column includes the stabilator and the cyclic through the mixing law.
  * The θnac column includes the rotation of the rotor force and the displacement of the hub, the nacelle CG and
    the total CG, because `geometry(θnac)` is re-evaluated.
  * Neglected: the change in $I_{yy}$ and the inertial reaction of the nacelles while they rotate.
* **B values** (per rad), printed by the script:
  * 5 m/s: $M_{\delta e}/I$ = −20, dominated by the cyclic.
  * 60 m/s: −14.4. At 95 m/s: −38, dominated by the stabilator. This is consistent with the dynamic pressure
    growing and the cyclic being phased out.
  * 95 m/s: $X_{\theta_0}/m$ = 67 (the propeller works as a throttle).

---

## Step 3 — Simulations

* **Method.** `solve_ivp` from x = 0, with the step applied at t = 0.
* **Durations.**
  * 15 s at 5 m/s, which is unstable (doubling time 6 s).
  * 120 s at 60 m/s, to cover about 2.5 phugoid periods.
  * 80 s at 95 m/s.
* **Step amplitudes.**
  * δe = −1° (stick aft).
  * θ0 = +1°.
  * θnac = +5° (aft/up). This sign is feasible at every speed: at 95 m/s θnac = 0 cannot decrease, and the XV-15
    nacelles go up to 95°.
* **Outputs.** Δu, Δα = (u0Δw − w0Δu)/V², q, Δθ, Δγ = Δθ − Δα. The linear steady state $-A^{-1}Bc$ is drawn as a
  dotted line when A is stable.
* **Self-check (assert).** At 95 m/s the end of the integration must equal $-A^{-1}Bc$.
  * It failed with the first choice of 40 s. I investigated before changing anything: the state at 40 s, 80 s and
    160 s converges to the steady state.
  * So the physics was right; 40 s is just too short for the 6.6 s half-time with that mode's large amplitude.
  * I extended the run to 80 s and the assert now passes.

---

## Step 4 — Checking the responses against physics

All of these were read off the figures and the printed steady states.

**Stabilator step:**
* 5 m/s: θ1s = −2.5 · 0.9 · (−1°) = +2.25°, which tilts the disc aft. The initial q > 0 and Δu < 0 confirm this.
  The unstable oscillation then grows.
* 60 and 95 m/s: a short-period spike in α and q, settling within about 2 s to Δα ≈ +0.9°.
  * At 60 m/s, the phugoid (about 45 s) is clearly visible.
  * At 95 m/s, a monotonic decay to Δu = −6.4 m/s and Δγ = +12°.
  * The large γ is explained by $X_u^r$: a speed loss of 6.4 m/s gives about 14 kN of extra thrust, which is about
    W sin 12°.

**Collective step:**
* 5 m/s: a climb following the heave subsidence (T½ ≈ 3 s). The large Δα and Δγ are a geometric effect of a
  climb rate of 2–3 m/s at V = 5 m/s.
* 60 m/s: a 6° climb at lower speed, through the phugoid.
* 95 m/s: Δu peaks at +2.7 m/s, then the aircraft settles in a 6° climb at Δu = +0.4 m/s. This is the throttle
  behaviour of an airplane, but without the oscillation.

**Nacelle step:**
* 5 m/s: thrust tilted aft gives a backward acceleration, then the oscillation.
* 60 m/s: Δu = −13 m/s and Δγ = +9°, as propulsive force is converted into lift.
* 95 m/s: elevator-like, nose-up, Δγ = +18°.

---

## Step 5 — LaTeX

* Section 2.6 adds the sensitivity table and its discussion.
* Section 3 covers the B matrix, the simulation set-up, 3 figures, a discussion per control with the comparison to
  a conventional airplane, and a summary.
* All quoted numbers were checked against the script output before committing.
* The document compiles without errors or overfull boxes (19 pages).

## Caveats

* The responses are linear. Values of tens of degrees (hover after 10 s, γ = 18° for a 5° nacelle step) show the
  trend only; the model is not valid there, but the results scale with the step amplitude.
* Stick-fixed with frozen collective: there is no RPM governor and no pilot.
* The nacelle step is instantaneous, and the nacelle inertia and the change in $I_{yy}$ are neglected.
