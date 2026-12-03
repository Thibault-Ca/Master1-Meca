# HW2 Part 1 — Detailed work log

This is a step-by-step account of how Part 1 was solved: what was read, every modelling decision and why it was
taken, every check, the problems found, and how they were fixed. The final answers themselves are in
`report_part1.md`; this file explains how they were obtained.

---

## Step 0 — Repository set-up

1. The repository `Thibault-Ca/Master1-Meca` was completely empty (no commits, no `main`).
2. Created branch `aerospace-dynamics` with `aerospace-dynamics/README.md` (a branch needs at least one commit to
   exist on GitHub).
3. For HW2, created `aerospace-dynamics/hw2/` and copied in the two inputs you uploaded:
   * `statement_hw2_v1.1.pdf` (the statement),
   * `xv15_hub_loads_dimensionless.csv` (rotor data).
4. Installed `scipy` and `matplotlib` (numpy and pandas were already present).

---

## Step 1 — Reading the statement

Read the 6 pages of the PDF and extracted what Part 1 needs:

* **Table 1** (geometry, masses, aero coefficients, rotor data); $l_{cg}$ is "??" in the table and fixed to 0.16 m
  for Part 1.
* **Lift model** Eq. (1): linear / saturation / deep-stall polar, $C_{L,\alpha}=2\pi/(1+2/AR)$, with separate
  parameters for wing-body and tail; tail symmetric.
* **Stabilator**: all-moving, $\alpha_t=\alpha-\epsilon+\delta_e$, $\epsilon=\epsilon_0+\frac{d\epsilon}{d\alpha}\alpha$ (Eq. 2).
* **Drag** Eq. (3), **nacelle drag** Eq. (4) (acts along $V_\infty$ at the nacelle CG, no lift).
* **Moments**: wing-body $C_m=C_{m_{00}}$ about its neutral point; tail moment about its own AC neglected.
* **Inertia**: linear in $\theta_{nac}$ (not needed for Part 1).
* **Rotors**: gimballed, modelled as articulated with $e=0$; $C_T$, $C_{Hx}$, $C_Q$ tabulated for $\theta_{1s}=0$;
  no rotor/airframe interaction; geometry and sign conventions in Fig. 3.
* **Mixing law** Eq. (5): $\theta_{1s}=k_c\max(0,1-V/V_c)\,\delta_e$, $k_c=-2.5$, $V_c=50$ m/s,
  $-20°\le\delta_e\le10°$.
* **Part 1 questions** Q1–Q6: level flight, three controls ($\delta_e$, $\theta_0$, $\theta_{nac}$), sweep
  $0\le\mu\le0.5$, $0\le\theta_{nac}\le90°$.

---

## Step 2 — Inspecting the rotor data

Loaded the CSV with pandas.

**Columns:** `theta0_deg, V_mps, shaft_pitch_deg, CHx, CT, CQ` (2520 rows).

**Grid** (found from the unique values):

| variable | values | count |
|---|---|---|
| $\theta_0$ | 0, 2, …, 28° | 15 |
| $V$ | 0, 5, …, 100 m/s | 21 |
| shaft pitch | 0, 15, 30, 45, 60, 75, 90, 95° | 8 |

15 × 21 × 8 = 2520, so it is a **full regular grid**, which allows `RegularGridInterpolator`.

**Identifying the conventions from the numbers** (nothing in the statement states them explicitly):

1. *What is "shaft_pitch"?* At $V=50$, $\theta_0=10°$ the values show the following trends with shaft pitch:
   * $C_{Hx}=0$ at shaft pitch 0, and it grows monotonically with shaft pitch;
   * $C_T$ is smallest at 0 and largest at 90–95°;
   * $C_Q$ becomes negative (windmilling/autorotation) at 95°.

   This is exactly the behaviour of a rotor whose shaft angle to the wind goes from **0° = axial flow
   (propeller)** to **90° = edgewise (helicopter in forward flight)**, with >90° meaning the flow comes up through the
   disc. Hence shaft pitch = $\alpha_r$ of Fig. 3 = angle between $V_\infty$ and the shaft.
2. *Which non-dimensionalisation?* Assumed the helicopter one, $C_T=T/(\rho A(\Omega R)^2)$, and checked it.
   * Hover thrust per rotor is $W/2 = 33\,354$ N, and $\rho A(\Omega R)^2 = 2.66\times10^6$ N.
   * This gives $C_T=0.0125$, i.e. $C_T/\sigma=0.14$, a typical blade loading.
   * The table gives $C_T=0.0125$ at $\theta_0\approx4.5°$, a sensible collective. $C_T\neq0$ at $\theta_0=0$
     because the XV-15 blades are strongly twisted.
   * Hover power: $C_Q\approx0.00107$ gives $P=C_Q\rho A(\Omega R)^3\approx625$ kW per rotor. This is below
     $P_{max}=1160$ kW, which is plausible.

   Convention confirmed. (If the propeller convention $T/(\rho n^2D^4)$ had been used, hover would have needed absurd
   collectives.)
3. *Sign of $C_{Hx}$:* $C_{Hx}\ge0$ for $\alpha_r>0$ and $C_{Hx}=0$ at $V=0$ or $\alpha_r=0$. This is a drag-like
   in-plane force pointing along the in-plane component of the relative wind. That matches the red arrow in Fig. 3
   ("aft/up").
4. *Speed range:* $\Omega R=550\cdot2\pi/60\cdot3.8=218.9$ m/s, so $V=100$ m/s is $\mu=0.457$. Reaching $\mu=0.5$
   ($V=109$ m/s) needs **extrapolation**. Noted as a limitation.

---

## Step 3 — Choosing frames and conventions

These choices are not dictated by the statement; each one was made and then kept consistent everywhere.

| Item | Choice | Reason |
|---|---|---|
| Axes | body axes, $x$ forward along the fuselage reference axis, $z$ down | standard flight-mechanics axes; reused in Part 2 |
| Origin | **total** CG (recomputed for each $\theta_{nac}$) | gravity then has no moment; the same origin is needed for Part 2 dynamics |
| Positions | Table 1 distances are measured **aft** of the datum, so $x=-l$ | Fig. 3: arrows for $l_{wb}, l_{nac}, l_t$ point towards the tail |
| $z_c=-0.4$ m | "height *above* the axis" negative means 0.4 m **below** the axis | Fig. 3 shows the airframe CG dot just below the axis |
| Tilt shaft, wing NP, tail | on the reference axis ($z=0$) | as drawn in Fig. 3 |
| Nacelle | unit vector $\mathbf s=(\cos\theta_{nac},-\sin\theta_{nac})$ (fwd, down); hub at $l_{hub}\mathbf s$, nacelle CG at $l_2\mathbf s$ from the tilt shaft | Fig. 3: nacelle CG lies between the tilt shaft and the hub |
| Level flight | $\gamma=0 \Rightarrow \theta=\alpha$ | |
| Rotor AoA | $\alpha_r=\alpha+\theta_{nac}$ | Fig. 3 measures both from the horizontal; the fuselage pitch adds to the nacelle tilt |
| $T$ direction | along $+\mathbf s$ | |
| $H_x$ direction | $\mathbf h=(-\sin\theta_{nac},-\cos\theta_{nac})$, i.e. aft in helicopter mode, up in airplane mode | Fig. 3 arrow, and the data sign from Step 2 |
| Moment | $M=z F_x - x F_z$ (nose-up positive) | standard |
| $\bar c$ | $S/b=1.60$ m | statement gives no chord, but $C_{m_{00}}$ needs one |

Checks on the hub-force direction:
* $\theta_{nac}=90°$: $\mathbf s=(0,-1)$ points up and $\mathbf h=(-1,0)$ points aft. ✓
* $\theta_{nac}=0$: $\mathbf s$ points forward and $\mathbf h$ points up, which is where the relative wind pushes
  in-plane at $\alpha>0$. ✓

Additional modelling decisions:
* **Negative $\alpha_r$** (shaft tilted below the wind, possible in airplane mode at negative $\alpha$) is not in
  the table. It is obtained by the axisymmetry of the rotor: $C_T, C_Q$ even and $C_{Hx}$ odd in $\alpha_r$.
* **Interpolation:** linear, with linear extrapolation outside the grid (`fill_value=None`).
* **Aerodynamic force directions:**
  * lift $\perp V_\infty$, drag $\parallel V_\infty$;
  * the tail force is *not* rotated by the downwash angle (small effect, neglected);
  * tail dynamic pressure = free-stream dynamic pressure.
* **Negative-$\alpha$ lift:**
  * Eq. (1) is written for $|\alpha|$. For the wing-body we use $C_L(\alpha)=C_{L0}+\mathrm{sign}(\alpha)\,(g(|\alpha|)-C_{L0})$.
  * For the tail ($C_{L0}=0$) this is exactly the odd symmetry the statement asks for.
* **Rotor torques:** the two rotors counter-rotate, so the torques cancel. With $e=0$ there is no hub moment.

---

## Step 4 — Writing the model (`model.py`)

Structure:

1. **Constants:** all of Table 1, plus derived values:
   * $R=3.8$ m, $\Omega R=218.9$ m/s, $A=\pi R^2$;
   * $AR_{wb}=6.12$, $AR_t=3.27$;
   * airframe mass $M_{af}=6800-2\cdot650=5500$ kg;
   * reference force $F_{ref}=\rho A(\Omega R)^2$, moment $F_{ref}R$, power $F_{ref}\Omega R$;
   * $C_W=W/F_{ref}=0.02506$.
2. **`Polar` class:** implements Eq. (1) (three branches) and Eq. (3) for a given set of polar parameters.
   * One instance for the wing-body ($C_{L0}=0.1$, 8/36/18/24°) and one for the tail ($C_{L0}=0$, 8/40/16/20°).
   * $C_{L,\alpha}$: wing-body 4.735/rad, tail 3.900/rad.
3. **`CD_nac`:** Eq. (4).
4. **`_load_rotor` / `rotor_coefs`:** builds three `RegularGridInterpolator`s on $(\theta_0, V, |\alpha_r|)$ and
   applies the sign symmetry.
5. **`theta1s`:** the mixing law, Eq. (5).
6. **`geometry(θ_nac)`:**
   * positions of the wing NP, tail, hub, nacelle CG and airframe CG relative to the datum;
   * computes the total CG $=(M_{af}\mathbf r_{af}+2M_{nac}\mathbf r_{nac})/M_{tot}$ and returns everything
     relative to it;
   * also returns $I_{yy}$ (linear interpolation, for Part 2) and $\mathbf s$.
7. **`loads(u, w, q, θ_nac, θ0, δe)`:** the core function. It returns the body-axis $X, Z, M$ about the CG
   (aero + rotor, **no gravity**), the power per rotor, and diagnostics. It was written general in $(u,w,q)$ so
   Part 2 can differentiate it directly. Its steps:
   * $V=\sqrt{u^2+w^2}$, $\alpha=\mathrm{atan2}(w,u)$;
   * lift unit vector $(\sin\alpha,-\cos\alpha)$ and drag unit vector $(-\cos\alpha,-\sin\alpha)$;
   * wing-body force at the NP, plus the moment $\tfrac12\rho V^2S\bar cC_{m_{00}}$;
   * tail: $\alpha_t=\alpha-\epsilon+\delta_e+q\,l_t/V$ (the $q$ term only matters in Part 2);
   * nacelles: $2\times$ drag at $\alpha_n=\alpha_r$, applied at the nacelle CG;
   * rotor: $C_H=C_{Hx}+C_T\theta_{1s}$ (from Q3), force $2F_{ref}(C_T\mathbf s+C_H\mathbf h)$ at the hub;
   * moments summed with $M=zF_x-xF_z$.

   At $V=0$, $\alpha$ evaluates to 0 and all aero terms vanish because $q_{dyn}=0$. The attitude only enters through
   gravity, which is added outside this function, so hover is handled correctly.

**Sanity checks run on the model:**
* $C_{L,\alpha}$ values as above.
* The wing-body $C_L$ at −30…90°:
  * peaks at 1.205 at 18° ($=\alpha_s$);
  * falls to 0 at 90°;
  * is continuous across the branch limits.
* $C_D$ is symmetric in $\alpha$ and reaches 1.3 at 90°.
* Geometry at $\theta_{nac}=90°$, positions relative to the total CG:
  * hub 6.5 cm aft of and 2.57 m above the CG;
  * airframe CG 1.5 cm forward of and 0.23 m below the total CG;
  * this is consistent with the nacelles raising the total CG.
* Hover evaluation at $\theta_0=4.5°$:
  * $Z=-66\,364$ N, against $W=66\,708$ N (just under);
  * $C_T=0.01247$, $P=623$ kW;
  * $M=-4\,294$ N·m nose-down, because the hub is slightly aft of the CG. This is why hover needs a correction
    (Q2).
* Speed: 1000 rotor interpolations take 0.3 s, which is acceptable for the trim grid.

---

## Step 5 — Q1: free-body diagram (`plot_fbd.py`)

Drew the fuselage outline, reference axis, nacelle, rotor disc and all forces at an example state
($\theta_{nac}=60°$, $\alpha=8°$):
* $L_{wb}$, $D_{wb}$ and $M_0$ at the neutral point;
* $L_t$ and $D_t$ at the tail, labelled with $\alpha_t=\alpha-\epsilon+\delta_e$;
* $2D_n$ at the nacelle CG;
* $2T$ and $2H_x$ (including $T\theta_{1s}$) at the hub;
* $M_{af}g$ at the airframe CG and $2M_{nac}g$ at the nacelle CG;
* $V_\infty$.

**Bugs found on the first render and fixed:**
* The weight arrows were not vertical. The earth-down vector in body axes had the wrong sign; it is now $-\mathbf e_L$.
* The $V_\infty$ arrow pointed forward. It now points aft and starts ahead of the nose.
* The thrust arrow was clipped and the labels overlapped. Fixed by setting the axis limits explicitly and moving
  the labels.

Re-rendered and visually checked:
* $T$ lies along the nacelle;
* $H_x$ is in the disc plane, pointing aft/up;
* lift is vertical and drag is horizontal-aft;
* the CG markers sit where Table 1 puts them.

---

## Step 6 — Q2: hover without cyclic (hand derivation + numeric check)

Reasoning:
* At $V=0$ there are no aerodynamic forces and $C_{Hx}=0$.
* Without cyclic, $\delta_e$ does nothing.
* The only non-weight force is therefore $2T$ along the shaft.

Equilibrium then needs:
1. **Force balance:** the shaft must be vertical ($\alpha+\theta_{nac}=90°$) and $2T=W$.
2. **Moment balance:** the thrust line must pass through the total CG. The nacelle CG is *on* the shaft axis, so
   this reduces to **the airframe CG lying on the shaft axis**. The shaft axis passes through the tilt shaft at
   $(-l_{nac},0)$, so $\tan\theta_{nac}=-z_c/(l_{cg}-l_{nac})$.

Numbers:
* The vector from the tilt shaft to the airframe CG is $(+0.08$ m forward, $0.4$ m down$)$.
* The upward shaft direction must be its opposite, which gives $\theta_{nac}=180°-\arctan(0.4/0.08)=101.31°$ and
  $\alpha=-11.31°$.
* This is outside the 0–90° nacelle range, so the aircraft cannot hover at $l_{cg}=0.16$ m without cyclic.
* The alternative reading, nacelles at 90° and a level fuselage, needs $l_{cg}=l_{nac}=0.24$ m.
* Collective: solved $C_T(\theta_0,0,\cdot)=C_W/2=0.012530$ with `brentq`, giving $\theta_0=4.562°$ and
  $P/P_{max}=0.540$.

---

## Step 7 — Q3: cyclic contribution (derivation)

* For a zero-offset rotor, feathering–flapping equivalence holds: cyclic $\theta_{1s}$ tilts the no-feathering
  plane relative to the shaft, and the tip-path plane follows it.
* In hover $\Delta\beta_{1c}=-\theta_{1s}$, and the same holds to first order in forward flight.
* With $e=0$ there is no hub moment. The rotor force stays normal to the tip-path plane and is therefore rotated by
  $\theta_{1s}$:
  $\Delta T=T(\cos\theta_{1s}-1)=\mathcal O(\theta_{1s}^2)$ and $\Delta H_x=T\sin\theta_{1s}\approx T\theta_{1s}$.
* Result: $\Delta C_{Hx}=C_T\theta_{1s}$, $\Delta C_T=0$, $\Delta C_Q\approx0$.

**Sign consistency check:**
* $\delta_e>0$ raises the tail lift, which pitches the nose down.
* Through the mixing law ($k_c<0$), $\delta_e>0$ gives $\theta_{1s}<0$, so $\Delta H_x<0$, i.e. the force tilts
  forward.
* At a hub above the CG, a forward force pitches the nose down. Stick, stabilator and cyclic all agree, which
  confirms the sign convention.

This term is the `CH = CHx + CT*theta1s(de, V)` line in `loads`.

---

## Step 8 — Q4: non-dimensional equations

* Divided the body-axis $X$, $Z$ balances (with gravity $X_g=-W\sin\alpha$, $Z_g=W\cos\alpha$) by $\rho A(\Omega R)^2$,
  and the moment by $\rho A(\Omega R)^2R$.
* The dynamic pressure becomes $\tfrac12\mu^2$, the areas appear as $S/A$, $S_t/A$, $S_n/A$, the weight as $C_W$,
  and the lever arms as $\hat{\mathbf r}=\mathbf r/R$.
* The equations, closure relations and constraints are written out in full in `report_part1.md`.
* The code computes exactly these residuals (`trim.residuals`): dimensional loads divided by $F_{ref}$ or $M_{ref}$.

---

## Step 9 — Q5: trim solver (`trim.py`)

**Problem per grid point.** Given $(\mu,\theta_{nac})$, find $(\alpha,\delta_e,\theta_0)$ that zero the 3
residuals. This is a square 3×3 nonlinear system.

**Why `least_squares` rather than `fsolve`:**
* the controls have hard limits ($\delta_e\in[-20,10]°$, $\theta_0\in[0,28]°$ = data range) and `least_squares`
  supports box bounds;
* when no trim exists it still returns the best compromise, so the failure can be detected and explained instead
  of diverging.

**Bounds on $\alpha$.** $[\max(-30°,-95°-\theta_{nac}),\ \min(30°,95°-\theta_{nac})]$:
* ±30° is a realistic fuselage-attitude limit. It is my choice, not given in the statement.
* The $\pm95°-\theta_{nac}$ part keeps $|\alpha_r|\le95°$, i.e. inside the rotor data.

**Convergence criterion.** A point counts as trimmed if every residual is below $10^{-4}C_W$.

**Robustness:**
* *Continuation:* along each $\theta_{nac}$ column, $\mu$ increases and the previous solution is the first guess.
  The neighbouring column's solution at the same $\mu$ is the second guess.
* *Fallback guesses:* $\alpha\in\{0,5,-5,90-\theta_{nac},15,-15\}°$ × three $(\delta_e,\theta_0)$ pairs.
  The $90°-\theta_{nac}$ guess is the hover-like attitude.
* `x_scale=0.1` and tight tolerances.

**Spot checks before the full run:**

| $\mu$ | $\theta_{nac}$ | trimmed | $\alpha$ | $\delta_e$ | $\theta_0$ |
|---|---|---|---|---|---|
| 0 | 90° | ✓ | −1.44° | −0.58° | 4.56° (= Q2 collective ✓) |
| 0 | 80° | ✓ | 7.31° | −1.08° | 4.55° (fuselage pitches up to re-erect the shaft ✓) |
| 0.1 | 90° | ✓ | −2.11° | 2.17° | 2.65° |
| 0.2 | 60° | ✓ | 14.28° | −6.56° | 0.01° |
| 0.3 | 30° | ✓ | 12.79° | −6.34° | 8.21° |
| 0.45 | 0° | ✓ | 6.63° | −3.61° | 22.97° |
| 0.2 | 0° | ✗ | | | (airplane mode too slow) |
| 0.45 | 90° | ✗ | | | (helicopter mode too fast) |

**Full run.** 26 values of $\mu$ × 37 values of $\theta_{nac}$ = 962 points took 4 min; 543 points are trimmed.
Results are saved in `trim_map.npz`. There is also a `--fine` option for a 51 × 91 grid, which was not run.

**Diagnosing the untrimmable regions.** Re-solved failing points and checked which bounds were active:

| point | result | cause |
|---|---|---|
| (0.1, 40°) | $\alpha$ stuck at the +30° bound | not enough lift: wing too slow, rotor thrust mostly horizontal (attitude limit / stall) |
| (0.3, 10°) | no bound active, residual ≈ 0.3% $C_W$ | wing beyond $C_{L_{max}}$, a genuine stall limit |
| (0.4, 90°) | $\delta_e$ stuck at +10° | stabilator saturation (nose-down authority exhausted) |
| (0.2, 62.5°), (0.22, 65°) | $\theta_0$ stuck at 0 with tiny residuals | needs negative collective, outside the data range (data limit, not physics) |

**Envelope boundaries** (extracted from the map):

| $\theta_{nac}$ | trimmable $\mu$ |
|---|---|
| 0° | 0.32–0.50 |
| 20° | 0.30–0.50 |
| 40° | 0.16–0.50 |
| 60° | 0–0.42 |
| 80° | 0–0.22 |
| 90° | 0–0.18 |

Cross-check: the airplane-mode limit of 0.32 corresponds to ≈70 m/s, against the wing-body stall speed
$\sqrt{2W/(\rho SC_{L_{max}})}\approx76$ m/s. It is slightly lower because the thrust has a lift component. ✓

---

## Step 10 — Figures (`plot_trim.py`)

* `fig_trim_variables.png`: filled contour maps of $\alpha$, $\delta_e$, $\theta_0$ and $\theta_{1s}$ over
  $(\mu,\theta_{nac})$. Untrimmable regions are hatched, and diverging colormaps are centred on 0 for signed
  variables.
* `fig_power_ratio.png`: map of $P_{req}/P_{max}$ with the $P=P_{max}$ contour and the minimum-power schedule
  overlaid. The $P=P_{max}$ contour never appears, because the ratio is always below 1.
* `fig_min_power.png`: minimum power over $\theta_{nac}$ versus $\mu$, compared with the fixed $\theta_{nac}=0°$
  and $90°$ lines.
* The script also prints the minimum-power schedule, and those numbers are used in the report.

The maps were inspected visually; the trends are summarised in the report (Q5 comments).

---

## Step 11 — Q6: power

* $P_{req}=\Omega Q$ per rotor, compared with $P_{max}=1160$ kW per engine. The cyclic does not change $C_Q$ to
  first order.
* Over the trimmable domain the ratio lies between **0.19 and 0.68**. Hover is at 0.54, and the bucket is ≈0.19 at
  $\mu\approx0.3$, $\theta_{nac}\approx30$–40°.
* The minimum-power schedule lies next to the low-speed trim boundary for $\mu\approx0.2$–0.3. There
  $\alpha\approx11$–16°, the wing is in the saturated part of its polar, and $\delta_e\approx-5$ to −9°.
* Conclusion: power is adequate everywhere, but flying exactly at minimum power leaves little stall and control
  margin. Because the valley is flat, flying the nacelles 10–15° higher costs little power and is safer.

---

## Step 12 — Report and corrections

* Wrote `report_part1.md`: conventions, Q1–Q6 answers, figures and limitations.
* **Self-review against the numbers.** Two statements in the first draft were not supported and were corrected:
  * "$\alpha\approx14$–16°, stabilator −8 to −9°" became "$\alpha\approx11$–16°, $\delta_e\approx-5$ to −9°",
    matching the printed schedule;
  * the claim that the trim is *unique* was removed. It was never verified.
* Committed and pushed as commit `443c7ca` on `aerospace-dynamics`.

---

## Assumptions to double-check against your course notes

1. $\alpha_r=\alpha+\theta_{nac}$, and shaft pitch 0° = axial flow (inferred from the data trends).
2. The positive $H_x$ direction (aft/up, Fig. 3) and the sign of the cyclic effect $\Delta C_{Hx}=+C_T\theta_{1s}$
   (chosen so that stick, stabilator and cyclic agree).
3. $z_c=-0.4$ m means 0.4 m *below* the reference axis.
4. The wing has no incidence relative to the fuselage axis ($\alpha_{wb}=\alpha$).
5. $\bar c=S/b$.
6. The tail force is not rotated by the downwash.
7. The ±30° attitude limit and the 0–28° collective limit both shape the trim boundaries.
8. Linear extrapolation of the rotor data above 100 m/s ($\mu>0.457$).

## Not done / not verified

* There is no automated self-check in the code yet (for example an assertion that hover trims at $\theta_0\approx4.56°$).
* Uniqueness of the trim solutions was not checked.
* The fine grid (`--fine`) was not run.
* Sensitivity to the interpolation method (linear vs. cubic) was not checked.
