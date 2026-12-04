# HW2 (LMECA2550) work log: every step, in order

Script: `hw2_code.py` (`python3 hw2_code.py` prints all answers and writes `figs/*.pdf`).
Report: `report.tex` → `report.pdf`. Interactive page: `viz/index.html`.

## 0. Reading the statement and choosing the model

- **Engine.** The F135 is modelled as an afterburning turbojet with a lift fan on the same shaft. The fan is clutched in during hover and out during cruise.
- **Losses.** The only losses are the compressor and turbine polytropic efficiencies (e_c = e_t = 0.9). Inlet, burners and nozzles are ideal. The lift fan is fully ideal.
- **Gas.** One gas everywhere: γ = 1.4, R = 287.05 J/(kg K), so cp = γR/(γ−1) = 1004.7 J/(kg K).
- **Fuel mass.** I neglect it in the mass balances (f ≪ 1), so the power balance is written per kg of air. This is what lets Q1(d) be written with only τt, τλ, τc, β and τlf, as the statement asks. Step 9 checks the effect of this choice.
- **Atmosphere.** T(z) = 288.15 − 0.00649 z from the statement. For the fan diameter I needed a pressure, so I used the hydrostatic law consistent with that lapse rate (sea level: 101 325 Pa).
- **Polytropic relations.** τc = πc^((γ−1)/(γ e_c)) and πt = τt^(γ/((γ−1) e_t)). With πc = 25 this gives τc = 2.7784, compared with 2.5098 for an isentropic compressor.

## 1. Q1(a): lift-fan specific thrust

1. The ideal inlet gives Tt12 = T0 τr and Pt12 = P0 πr.
2. The ideal fan gives Tt13 = Tt12 τlf and Pt13 = Pt12 τlf^(γ/(γ−1)).
3. The ideal nozzle expands to P0, so T1e = Tt13 (P0/Pt13)^((γ−1)/γ) = T0. The exit static temperature returns to ambient because the whole cycle is isentropic.
4. Then u1e² = 2 cp (Tt13 − T1e) = 2 cp T0 (τr τlf − 1), and F/ṁ = u1e − u0.
5. In hover (M0 = 0) this becomes **F_lf/ṁ_lf = √(2 cp T0 (τlf − 1))**.

## 2. Q1(b): τlf

- F/ṁ = 89 000 / 200 = 445 m/s.
- Inverting step 1: τlf = 1 + 445² / (2 · 1004.7 · 288.15) = **1.3420**, so πlf = 2.800.
- Fan power: ṁ cp T0 (τlf − 1) = 19.8 MW.
- The code asserts that putting τlf back into the formula of step 1 returns 445 m/s.

## 3. Q1(c): fan diameter

1. **Assumption:** fan-face Mach number M12 = 0.5. Fans are designed for about 0.4–0.6, to keep the blade-relative flow transonic at most.
2. The mass-flow function ṁ√Tt/(A Pt) = √(γ/R) M (1 + 0.2 M²)^(−3), evaluated with Tt = 288.15 K and Pt = 101 325 Pa, gives A = 1.111 m².
3. **Diameter:**
   - D = 1.19 m without a hub.
   - D = 1.25 m with a hub-to-tip ratio of 0.3.
   - The sensitivity plot shows 1.30 m at M = 0.4 and 1.12 m at M = 0.6.
   - The real fan is about 1.3 m, so the estimate is consistent.

## 4. Q1(d): power balance in hover

1. Turbine power equals compressor power plus fan power: ṁc cp (Tt4 − Tt5) = ṁc cp (Tt3 − Tt2) + β ṁc cp (Tt13 − Tt12).
2. Divide by ṁc cp T0. With τr = 1 this gives **τλ (1 − τt) = (τc − 1) + β (τlf − 1)**.

## 5. Q1(e): τt in hover

- τλ = 1800 / 288.15 = 6.2467.
- τt = 1 − (1.7784 + 2 · 0.3420) / 6.2467 = **0.6058**, so πt = 0.1424.
- 28% of the turbine work goes to the fan.

## 6. Q1(f): maximum hover weight

1. ṁc = 200 / β = 100 kg/s.
2. Nozzle pressure ratio Pt9/P0 = πc πt = 3.56. With Tt9 = Tt7 = 2200 K, T9 = 1530.6 K.
3. u9 = √(2 cp (2200 − 1530.6)) = 1159.8 m/s, so Fc = 116.0 kN.
4. Both jets point down, so **W_max = 116.0 + 89 = 205.0 kN, i.e. 20.9 t**.
5. Fuel: f_b = cp T0 (τλ − τc) / LHV = 0.0234 and f_AB = cp (Tt7 − Tt5) / LHV = 0.0259.

## 7. Q2(a): z_R(M0)

1. **Reasoning.**
   - The off-design power balance at fixed τt is τr (τc − 1) = τλ (1 − τt).
   - So the compressor point depends only on τλ/τr = Tt4/Tt2.
   - Tt4 is fixed at 1800 K, so the design point requires the hover value Tt2 = 288.15 K.
2. **Formula:** T(z) · τr(M0) = 288.15 gives **z_R = (288.15 / 0.00649) (1 − 1/τr)**.
3. **Design point:** z_R(0.9) = 6189.9 m, with T0 = 247.98 K and P0 = 45.97 kPa.
4. **Footnote (z > 11 km).**
   - z_R reaches 11 km at M0 = 1.2833.
   - Above 11 km T is constant, so on-design operation is possible only at exactly M0 = 1.283, at any altitude.
   - Above that Mach number it is impossible, because the air is never cold enough.

## 8. Q2(b): rubber engine at z = 6190 m

- **What varies with M0:** τt = 1 − τr (τc − 1)/τλ. All the other design values stay fixed.
- **Formulas:**
  - Pt9/P0 = πr πc πt, then u9 from the isentropic nozzle and F/ṁ = u9 − u0.
  - Fuel: f = f_b + f_AB, which simplifies to cp (Tt7 − Tt2)/LHV. This was checked numerically.
  - TSFC = f/(F/ṁ).
  - Efficiencies: ηth = ½(u9² − u0²)/(f LHV), ηp = 2u0/(u9 + u0), η0 = ηth ηp.
- **Results:** see the table in the report (for example M0 = 0.9 gives F/ṁ = 1206 N s/kg, TSFC = 37.0 g/(kN s) and η0 = 0.178).
- **Trends:**
  - F/ṁ goes down with M0, while TSFC and ηp go up.
  - ηth peaks near M0 ≈ 1.9. Beyond that the turbine takes more work, so πt and the afterburner's pressure ratio fall.

## 9. Q2(c): τt in cruise

- **τt = 1 − τr (τc − 1)/τλ = 1 − 1.162 · 1.7784 / 7.2587 = 0.7153**, so πt = 0.2717.
- This is larger than in hover because the fan no longer takes power.
- **Fuel-mass check:** with (1+f) kept in the power balance (hover), τt changes by 1.5% and the thrust by 5%.

## 10. Q2(d): cycle at M0 = 0.9

- **Stations:** see the table in the report. Tt3 = 800.6 K, Pt3/P0 = 42.3, Tt5 = 1287.6 K, Pt5/P0 = 11.5 and T9 = 1095 K.
- **Velocities:** u9 = 1490 m/s against u0 = 284 m/s, so F/ṁ = 1206 N s/kg.
- **How the T-s diagram is built:**
  - Entropy: s − s0 = cp ln(T/T0) − R ln(P/P0).
  - Process paths: polytropic compression P ∝ T^(γ e_c/(γ−1)) and expansion P ∝ T^(γ/((γ−1) e_t)), isobaric heat addition, isentropic inlet and nozzle, and closure at P0.
- **Self-checks in the code:**
  - the cycle closes, with s back to 0 at the end;
  - q_in − q_out equals ½(u9² − u0²) to 1e-6.

## 11. Q2(e): off-design at fixed z

1. **Fixed quantities:** τt = 0.7153 (choked turbine and nozzle), Tt4, Tt7, and T0 (fixed altitude).
2. **Compressor:** τc = 1 + (τr,R/τr)(τc,R − 1).
3. **Mass flow:** ṁ/ṁR = πr πc / (πr,R πc,R).
4. **Self-check:** at M0 = 0.9 the off-design and rubber results are identical (asserted).
5. **Results:**
   - πc = 32.9 at M0 = 0.3, 25 at 0.9 and 11.1 at 2.0.
   - Thrust is 0.93 of the design value at M0 = 0.3 and 1.69 at M0 = 2.0.
   - f is identical to the rubber engine's, because f = cp (Tt7 − Tt2)/LHV.
   - F/ṁ and TSFC are within a few % of the rubber engine. The off-design engine is better below 0.9 and above 1.64.

## 12. Q2(f): off-design T-s

- **Cases:** M0 = 0.3, 1.5 and 2.0 against the design point, all at the same reference state.
- **Temperatures:** Tt2 = 252, 288, 360 and 446 K. The compressor ΔT is 512 K in every case, and the turbine and afterburner ΔT are also identical.
- **Pressures:** Pt9/P0 = 9.5, 11.5, 16.3 and 23.6, so T9 = 1156, 1095, 992 and 891 K.
- **Conclusion:** at high M0 less heat is rejected per unit of heat added, so ηth is higher.

## 13. Corrections made while writing

- The first draft of the report had the Q2(f) temperatures Tt2 and the M0 = 0.3 nozzle ratio Pt9/P0 written from memory, and they were wrong. I recomputed them with the script and fixed them.
- The τt sensitivity to the fuel mass is 1.5%, not 2%.
