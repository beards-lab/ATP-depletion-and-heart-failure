# Is the trabecula free of the last contraction's phosphate after 1, 3 or 5 minutes of rest?

*2026-12-07* · four 2026 preparations (measured width and thickness, contraction logs) and the 2022 mean; diffusion calculation, no cross-bridge model
**Status:** done   **Issue:** #124
**Branch / commit:** `124-metabolite-washout`   **Builds on:** [`PiAccumulation/plan.md`](../PiAccumulation/plan.md) (design only: for a cylinder of guessed radius, phosphate equilibrates in 1–6 s and builds up by about 1 mM during a contraction)
**Authors:** Claude (AI agent) · **Reviewed by:** — · **Last rewritten:** 2026-12-07 (#124)

## Question
Between contractions the muscle rests for a few minutes in relaxing solution. How fast do phosphate, ATP, creatine phosphate and calcium exchange between the bath and the core of the preparation, and is the phosphate made during one contraction gone before the next one starts?

## Answer
Yes. On diffusion, the preparation is free of the previous contraction's phosphate well before the shortest rest tested.

- **Phosphate (Pi)** leaves with a time constant of **1.0 to 2.1 s**, depending on the preparation (0.5 to 3.1 s over the uncertainty of the diffusion coefficient). Less than 1 % is left after **4 to 9 s** (14 s in the worst case). After 1 min the fraction left is below 10⁻⁸ in every case; 3 and 5 min add nothing.
- **Creatine phosphate, ATP and calcium carried by the EGTA buffer** exchange with time constants (same definition) of 1.1–2.4 s, 1.9–4.2 s and 1.5–3.1 s.
- **Measured check.** In all 13 contractions that develop active force (relaxed and inhibitor runs excluded), force rises to its plateau in 1.1–2.2 s (20 to 80 %) after the move into activating solution and falls in about 1.0 s (80 to 20 %) after the move back. Both are complete within 3 s.
- The 11/19 preparation, twice as wide as the others, exchanges **2.1 times slower** than the thinnest one, but only 15 % slower than a preparation with the mean dimensions of the lab's 2022 paper (Beard et al. 2022).

**Prediction** (from the issue's Plan): time constants of 1 to 2.5 s and a force decay of a few seconds → held.

## What it changes
Phosphate carried over from the previous contraction can be ruled out as a cause of the force loss between contractions (rundown). The rest time can be chosen for other reasons; 1 min is enough for the metabolites. Decision asked: none.

## Key figure
![Accumulated Pi falls below 1 % within 15 s in every prep; the shortest rest tested is 1 min](figures/fig1_pi_left.png)

Each line is the fraction of the phosphate accumulated during a contraction that is still in the preparation; the bands span the uncertainty of the diffusion coefficient.

## Main caveat
The calculation holds the bath concentration at the surface of the preparation. An unstirred layer of solution around it, or old solution clinging to it when it is moved to the next bath, would slow the exchange. The measured force rise and fall, complete within 3 s, limit how much.

---

## Details

### Method
**Geometry.** The cross-section is an ellipse whose axes are the measured width W and thickness T (experimenter's message of 2026-12-07; stored in `data/<prep>/dimensions.md`). Diffusion along the length is ignored (length 555–837 µm against 78–220 µm across).

| Preparation | W (µm) | T (µm) |
|---|---|---|
| 03/27/2026 | 87 | 78 |
| 04/03/2026 | 93 | 82 |
| 04/10/2026 | 111 | 99 |
| 11/19/2026 | 220 | 91 |
| Beard 2022, mean | 137 | 97 |

**Diffusion.** `scripts/washout.py` solves the diffusion equation in the ellipse with the surface held at the bath concentration. It builds the Laplacian on a grid of one quadrant (64 × 64 cells) and takes all its modes from one eigen-decomposition, so the time courses are exact for the grid. On a circle it reproduces the closed-form answers to 0.2 % (first eigenvalue 5.7827 against 5.7832). The **time constant** quoted is that of the slowest mode: after the first fraction of a second, everything decays with it.

**Phosphate at the end of a contraction.** The preparations are activated for about 14 s (13.7–14.9 s in the logs), which is 7 to 14 phosphate time constants, so the profile at the end is the steady one for uniform production. The fraction left during the rest is computed from that profile. It does not depend on how much phosphate was made.

**Diffusion coefficients in the filament lattice** (µm²/s; low, central, high):

| Solute | D | Basis |
|---|---|---|
| Phosphate (Pi) | 200, 300, 600 | central value as in `PiAccumulation/plan.md`; ³¹P NMR in frog muscle (Yoshizaki et al. 1982) |
| Creatine phosphate (CrP) | 150, 260, 350 | same NMR work |
| ATP | 100, 150, 250 | skinned frog fibres (Kushmerick & Podolsky 1969) |
| Ca carried by EGTA | 100, 200, 400 | EGTA and CaEGTA are anions of about ATP's size; no direct measurement |
| Ca without a buffer | 7, 14, 30 | Kushmerick & Podolsky 1969; shown for contrast only |

These values are quoted from memory of the papers and were **not re-read in this session**. The answer uses the whole range, and the measured force rise below checks it independently.

**Force rise and fall.** Each per-contraction log (`*Log*.txt`, 10 ms sampling) is smoothed with a 150 ms median to remove the spikes of the bath change. The rise is timed from 20 to 80 % between the level before activation and the plateau just before the first length protocol. The fall is timed from 80 to 20 % between the level after the last protocol and the relaxed baseline. Runs with less than 10 kPa of active force (relaxed, inhibitor) are left out; 13 contractions remain.

### Results

**Time constants (s), central diffusion coefficient; range over the diffusion coefficient in brackets.**

| Preparation | Pi | CrP | ATP | Ca via EGTA | Ca, no buffer |
|---|---|---|---|---|---|
| 03/27 | 0.97 (0.49–1.46) | 1.12 (0.83–1.94) | 1.94 (1.17–2.92) | 1.46 (0.73–2.92) | 21 (10–42) |
| 04/03 | 1.09 (0.55–1.64) | 1.26 (0.93–2.18) | 2.18 (1.31–3.27) | 1.64 (0.82–3.27) | 23 (11–47) |
| 04/10 | 1.57 (0.79–2.36) | 1.82 (1.35–3.15) | 3.15 (1.89–4.72) | 2.36 (1.18–4.72) | 34 (16–67) |
| 11/19 | 2.08 (1.04–3.12) | 2.40 (1.79–4.17) | 4.17 (2.50–6.25) | 3.12 (1.56–6.25) | 45 (21–89) |
| Beard 2022 mean | 1.81 (0.91–2.72) | 2.09 (1.55–3.62) | 3.62 (2.17–5.44) | 2.72 (1.36–5.44) | 39 (18–78) |

![Every small solute equilibrates in seconds; the wide 11/19 prep is about 2x slower than 03/27](figures/fig3_time_constants.png)

Calcium is the one solute that would be slow on its own (tens of seconds), because it binds to the filaments. With EGTA buffers in both solutions it is carried in and out by the buffer, at the speed of a small anion.

**Phosphate left after a contraction.**

| Preparation | Excess at the end of a contraction, mean / core (mM per mM/s of production) | Below 1 % after (s), central / slow D | Left after 1 min, central / slow D |
|---|---|---|---|
| 03/27 | 0.70 / 1.41 | 4.4 / 6.7 | 10⁻²⁷ / 10⁻¹⁸ |
| 04/03 | 0.79 / 1.58 | 5.0 / 7.5 | 10⁻²⁴ / 10⁻¹⁶ |
| 04/10 | 1.14 / 2.27 | 7.2 / 10.8 | 10⁻¹⁷ / 10⁻¹¹ |
| 11/19 | 1.47 / 2.95 | 9.4 / 14.1 | 10⁻¹³ / 10⁻⁸ |
| Beard 2022 mean | 1.30 / 2.61 | 8.3 / 12.4 | 10⁻¹⁵ / 10⁻¹⁰ |

The second column turns a production rate into a concentration. At the measured ATPase of rat trabeculae (0.45 mM/s, Ebus & Stienen, as cited in the plan) the mean excess is 0.3 to 0.7 mM; at the model's turnover (2.1 mM/s) it is 1.5 to 3.1 mM. Whatever the amount, 1 min removes it, and so do 3 and 5 min.

**The width of the 11/19 preparation.** For an ellipse the rate is set mostly by the short axis, so doubling the width does not double the time. The 11/19 preparation is 2.1 times slower than 03/27 and 1.15 times slower than the mean 2022 preparation. During a contraction its core holds about twice the excess phosphate of 03/27 (2.95 against 1.41 mM per mM/s). So a metabolite gradient *during* activation is about twice as large in this preparation as in the thin ones, and similar to that of the 2022 preparations. Between contractions the width makes no difference.

**Measured force rise and fall.**

![Force after the move into activating (top) and relaxing (bottom) solution, against diffusive exchange of a small solute](figures/fig2_force_rise_fall.png)

| Preparation | n | Rise, 20–80 % (s) | Fall, 80–20 % (s) | Predicted for Ca via EGTA, D 400 to 100 (s) |
|---|---|---|---|---|
| 03/27 | 3 | 1.23 | 1.00 | 0.87–3.47 |
| 04/03 | 2 | 1.10 | 1.08 | 0.97–3.89 |
| 04/10 | 2 | 1.19 | 1.02 | 1.41–5.62 |
| 11/19 | 6 | 2.21 | 0.98 | 1.80–7.19 |

(Medians per preparation. Single contractions: rise 0.84–2.34 s, fall 0.67–2.12 s.)

- **The rise behaves like diffusion.** It has the shape of the predicted curve, and it is 1.9 times slower in the wide 11/19 preparation than in the three thin ones (predicted 1.3 to 2.1). Read as pure diffusion, the rise gives an effective diffusion coefficient of 280–470 µm²/s for the calcium carrier in these preparations. This is a lower bound, because activation of the filaments also takes time. It sits at the upper end of the assumed range, so the central time constants above are, if anything, too long.
- **The fall does not scale with size** (about 1.0 s in every preparation) and is faster than the mean concentration would fall. Force is switched off once calcium drops below its threshold, which happens long before the exchange is complete, so the fall says less about diffusion than the rise. It still shows that the relaxing solution reaches the whole cross-section within 2 to 3 s.

**What the Carlson, Vigoreaux & Maughan paper adds.** The paper the PI remembered is Carlson BE, Vigoreaux JO, Maughan DW (2014), *Diffusion coefficients of endogenous cytosolic proteins from rabbit skinned muscle fibers*, Biophys J 106(4):780–792, [doi:10.1016/j.bpj.2013.12.044](https://doi.org/10.1016/j.bpj.2013.12.044). Fibres skinned under oil are moved into salt solution, and the efflux of 11 cytosolic proteins over time is fitted with a radial diffusion model whose diffusion coefficient depends on time and position. Its method is the one used here on the force rise: fit a time course to diffusion in the measured cross-section. Its numbers do not transfer: they are for proteins, which leave the lattice orders of magnitude more slowly than small solutes (the abstract gives about 10⁻¹⁰ cm²/s at the start of efflux). Only the abstract was read; the full text was not accessible in this session. The paper does raise one point for this project: the creatine kinase added to the solutions is a protein, and whether it reaches the core in the time of an experiment is not known.

### Other caveats
- **Temperature** of the rig is not recorded. Diffusion coefficients change by about 2–3 % per °C, well inside the ranges used.
- **Force is not concentration.** The rise and fall times bound the exchange time; they do not measure a phosphate time constant.
- **Phosphate binding** inside the preparation is not included. Binding would slow the exchange, as it does for calcium; nothing known suggests it is large for phosphate.
- **Elliptical cross-section** is an assumption. A rectangle of the same W and T gives time constants 15 to 17 % longer.
- **04/10** has two contractions whose rise times differ by a factor of 1.8 (0.84 and 1.54 s); its median is not well determined.
- The solution recipes (EGTA, creatine phosphate) were taken as in the plan and Beard 2022, not confirmed for the 2026 experiments.

### Next steps
- [ ] The phosphate transient *during* activation (planned as "Pi Stage 0", #56) can reuse the ellipse solver and the effective diffusion coefficient read from the force rise.
- [ ] Ask the experimenter whether the bath is stirred and how long a transfer takes; it would turn the main caveat into a number.
- [ ] Estimate how long the added creatine kinase needs to reach the core, with protein diffusion coefficients from the full text of Carlson et al. 2014.

### Reproduce
```
python Analyses/26-12-07-MetaboliteWashout/scripts/washout.py [path to data/]
```
Python 3.10, numpy, matplotlib. About 45 s. Reads `data/<prep>/dimensions.md` and `data/<prep>/*Log*.txt` (git-ignored; by default from the main checkout). Writes `results/*.csv`, `results/run_log.txt` when redirected, and the three figures.
