# Is the trabecula free of the last contraction's phosphate after 1, 3 or 5 minutes of rest?

*2026-12-07* · four 2026 preparations (measured width and thickness, contraction logs) and the 2022 mean; diffusion calculation, no cross-bridge model
**Status:** done   **Issue:** #124
**Branch / commit:** `124-metabolite-washout`   **Builds on:** [`PiAccumulation/plan.md`](../PiAccumulation/plan.md) (design only: for a cylinder of guessed radius, phosphate equilibrates in 1–6 s and builds up by about 1 mM during a contraction)
**Authors:** Claude (AI agent) · **Reviewed by:** — · **Last rewritten:** 2026-12-07 (#124)

## Question
Between contractions the muscle rests for a few minutes in relaxing solution. How fast do phosphate, ATP, creatine phosphate and calcium exchange between the bath and the core of the preparation, and is the phosphate made during one contraction gone before the next one starts?

## Answer
Yes. On diffusion, the preparation is free of the previous contraction's phosphate before the shortest rest tested, by a wide margin if the bath is stirred and by a small one if it is not.

- **Phosphate (Pi)** leaves with a time constant of **1.0 to 2.1 s**, depending on the preparation (0.5 to 3.1 s over the uncertainty of the diffusion coefficient). Less than 1 % is left after **4 to 9 s** (14 s in the worst case). After 1 min the fraction left is below 10⁻⁸; 3 and 5 min add nothing.
- **With an unstirred layer** of 50 µm of solution around the preparation (an upper bound), the time constant is 5 to 8 s (12 s in the worst case). At most 0.6 % is then left after 1 min, and less than 10⁻⁶ after 3 min.
- **Creatine phosphate, ATP and calcium carried by the EGTA buffer** exchange with time constants (same definition) of 1.1–2.4 s, 1.9–4.2 s and 1.5–3.1 s.
- **Measured check.** After the move back to relaxing solution, force falls within 3 s in all 13 contractions that develop active force. After the move into activating solution, force rises from 20 to 80 % of its plateau in 0.8–1.5 s in the three thin preparations and in 3.1–6.6 s in the wide 11/19 preparation.
- The 11/19 preparation, twice as wide as the others, is calculated to exchange **2.1 times slower** than the thinnest one, and 15 % slower than a preparation with the mean dimensions of the lab's 2022 paper (Beard et al. 2022).

**Prediction** (from the issue's Plan): time constants of 1 to 2.5 s → held (1.0–2.1 s). A force decay of a few seconds, and not of tens of seconds → no decay of tens of seconds was found; the fall is faster than predicted (about 1 s) and is not a measure of diffusion.

## What it changes
Phosphate carried over from the previous contraction is not a plausible cause of the force loss between contractions (rundown): on the stated assumptions it is ruled out by many orders of magnitude with a stirred bath and is below 1 % without stirring. This covers carry-over only. It does not cover phosphate already in the solutions, or the excess inside the preparation *during* a contraction. A rest of 1 min is enough for the metabolites; 3 min removes the dependence on stirring. Decision asked: none.

## Key figure
![Accumulated Pi falls below 1 % within 15 s in every prep; the shortest rest tested is 1 min](figures/fig1_pi_left.png)

Each line is the fraction of the phosphate accumulated during a contraction that is still in the preparation, with the bath concentration held at its surface; the bands span the uncertainty of the diffusion coefficient.

## Main caveat
Whether the bath is stirred, and how long a transfer takes, is not known. The figure assumes a stirred bath; the unstirred bound above is the other end. The answer would flip only if phosphate diffused more than six times slower than assumed (below about 50 µm²/s), which nothing indicates.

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

**Unstirred layer.** As an upper bound, the same calculation is run on an ellipse 100 µm larger in both axes: 50 µm of stagnant solution all round, given the lattice's (lower) diffusion coefficient.

**Phosphate at the end of a contraction.** The preparations are activated for about 14 s (13.7–14.9 s in the logs), which is 7 to 14 phosphate time constants, so the profile at the end is the steady one for uniform production. The fraction left during the rest is computed from that profile. It does not depend on how much phosphate was made.

**Diffusion coefficients in the filament lattice** (µm²/s; low, central, high):

| Solute | D | Basis |
|---|---|---|
| Phosphate (Pi) | 200, 300, 600 | central value as in `PiAccumulation/plan.md`; ³¹P NMR in frog muscle found Pi and CrP at about half their rate in water (Yoshizaki et al. 1982, Biophys J 38:209) |
| Creatine phosphate (CrP) | 150, 260, 350 | same NMR work |
| ATP | 100, 150, 250 | frog muscle fibres, about half the rate in water (Kushmerick & Podolsky 1969, Science 166:1297) |
| Ca carried by EGTA | 100, 200, 400 | EGTA and CaEGTA are anions of about ATP's size; no direct measurement |
| Ca without a buffer | 7, 14, 30 | about 50 times slower than in water (Kushmerick & Podolsky 1969); shown for contrast only |

The magnitudes were checked against the abstracts of the two papers; the full texts were not read. The upper value for Pi is close to its rate in water. The answer uses the whole range.

**Force rise and fall.** Each per-contraction log (`*Log*.txt`, 10 ms sampling) is smoothed with a 150 ms median to remove the spikes of the bath change. Runs with less than 10 kPa of active force (relaxed, inhibitor) are left out; 13 contractions remain.
- *Fall:* timed from 80 to 20 % between the level after the last protocol and the relaxed baseline; "complete" is the time to 95 % of the drop.
- *Rise:* timed from 20 to 80 % between the level before activation and the plateau. The first length protocol starts about 4 s after the rise begins. Where force is still rising by more than 5 % per second in the last second before it, there is no plateau to read: the plateau is then extrapolated with a single exponential fitted from half force on, and the rise is timed against it.

No exponential is fitted to the rise or fall as a whole; the times are crossing times.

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

**Phosphate left after a contraction, stirred bath.**

| Preparation | Excess at the end of a contraction, mean / core (mM per mM/s of production) | Below 1 % after (s), central / slow D | Mean left after 1 min, central / slow D |
|---|---|---|---|
| 03/27 | 0.70 / 1.41 | 4.4 / 6.7 | 10⁻²⁷ / 10⁻¹⁸ |
| 04/03 | 0.79 / 1.58 | 5.0 / 7.5 | 10⁻²⁴ / 10⁻¹⁶ |
| 04/10 | 1.14 / 2.27 | 7.2 / 10.8 | 10⁻¹⁷ / 10⁻¹¹ |
| 11/19 | 1.47 / 2.95 | 9.4 / 14.1 | 10⁻¹³ / 10⁻⁸ |
| Beard 2022 mean | 1.30 / 2.61 | 8.3 / 12.4 | 10⁻¹⁴ / 10⁻¹⁰ |

The core holds about 1.2 times the mean fraction (at most 5 × 10⁻⁹ after 1 min). After 3 and 5 min the numbers are smaller than anything measurable.

The second column turns a production rate into a concentration. At the measured ATPase of rat trabeculae (0.45 mM/s, Ebus & Stienen, as cited in the plan) the mean excess is 0.3 to 0.7 mM; at the model's turnover (2.1 mM/s) it is 1.5 to 3.1 mM.

**With an unstirred layer of 50 µm (upper bound).**

| Preparation | Pi time constant (s), central / slow D | Below 1 % after (s), central / slow D | Left after 1 min / 3 min, slow D |
|---|---|---|---|
| 03/27 | 4.8 / 7.2 | 22 / 33 | 2 × 10⁻⁴ / 10⁻¹¹ |
| 04/03 | 5.1 / 7.6 | 23 / 35 | 4 × 10⁻⁴ / 5 × 10⁻¹¹ |
| 04/10 | 6.0 / 9.1 | 28 / 41 | 1 × 10⁻³ / 2 × 10⁻⁹ |
| 11/19 | 7.8 / 11.7 | 36 / 53 | 6 × 10⁻³ / 2 × 10⁻⁷ |
| Beard 2022 mean | 6.6 / 9.9 | 30 / 45 | 2 × 10⁻³ / 10⁻⁸ |

This is where the rest time matters: without stirring, 1 min leaves up to 0.6 % and 3 min leaves nothing.

**The width of the 11/19 preparation.** For an ellipse the rate is set mostly by the short axis, so doubling the width does not double the time. The 11/19 preparation is calculated to be 2.1 times slower than 03/27 and 1.15 times slower than the mean 2022 preparation. During a contraction its core holds about twice the excess phosphate of 03/27 (2.95 against 1.41 mM per mM/s). So a metabolite gradient *during* activation is about twice as large in this preparation as in the thin ones, and similar to that of the 2022 preparations. Between contractions the width makes no difference to the answer.

**Measured force rise and fall.**

![Force after the move into activating (top) and relaxing (bottom) solution, against diffusive exchange of a small solute](figures/fig2_force_rise_fall.png)

| Preparation | Contraction | Rise 20–80 % (s) | Plateau reached before the protocol | Fall 80–20 % (s) | Fall complete after (s) |
|---|---|---|---|---|---|
| 03/27 | 8 mM | 1.23 | yes | 0.96 | 1.6 |
| 03/27 | 2 mM | 0.92 | yes | 2.12 | 2.9 |
| 03/27 | 8 mM repeat | 1.24 | yes | 1.00 | 1.6 |
| 04/03 | 8 mM | 1.17 | yes | 1.47 | 2.6 |
| 04/03 | 2 mM | 1.02 | yes | 0.69 | 2.0 |
| 04/10 | 2 mM | 1.54 | yes | 0.67 | 1.6 |
| 04/10 | 8 mM | 0.84 | yes | 1.38 | 2.3 |
| 11/19 | 8 mM conditioning | 4.35 | no, 76 % | 0.99 | 1.7 |
| 11/19 | 8 mM (3) | 3.27 | no, 85 % | 1.10 | 2.0 |
| 11/19 | 2 mM (4) | 6.58 | no, 56 % | 0.86 | 1.5 |
| 11/19 | 8 mM (5) | 3.11 | no, 85 % | 0.98 | 1.8 |
| 11/19 | 4 mM (6) | 3.58 | no, 82 % | 0.85 | 1.5 |
| 11/19 | 8 mM (7) | 3.69 | no, 79 % | 1.04 | 1.9 |

Medians: rise 1.23, 1.10, 1.19 and 3.63 s; fall 1.00, 1.08, 1.02 and 0.98 s. For calcium carried by EGTA the calculation predicts 0.9–3.5 s (03/27) to 1.8–7.2 s (11/19) for the mean concentration.

- **The rise is in the range diffusion predicts.** Read as pure diffusion it gives an effective diffusion coefficient for the calcium carrier of 280–470 µm²/s in the thin preparations and about 200 µm²/s in the wide one, all inside the assumed 100–400. This is a rough reading: activation of the filaments adds time, while the steep dependence of force on calcium lets force run ahead of the mean concentration.
- **The wide preparation is slower, by more than its size predicts** (about 3 times against 2.1). Its rise times rest on an extrapolated plateau and are uncertain, the 2 mM one most of all. The size effect also rests on this one preparation: among the three thin ones, 04/10 is larger than 03/27 and not slower.
- **In the 11/19 preparation the protocols started before force had levelled.** Force had reached 76–85 % of its extrapolated plateau at 8 and 4 mM ATP, and 56 % at 2 mM.
- **The fall does not scale with size** (about 1.0 s in every preparation). Force switches off once calcium in the core drops below its threshold, which needs only a part of the exchange. The fall shows that the relaxing solution acts on the core within 2 to 3 s; it does not time the full exchange.

**What the Carlson, Vigoreaux & Maughan paper adds.** The paper the PI remembered is Carlson BE, Vigoreaux JO, Maughan DW (2014), *Diffusion coefficients of endogenous cytosolic proteins from rabbit skinned muscle fibers*, Biophys J 106(4):780–792, [doi:10.1016/j.bpj.2013.12.044](https://doi.org/10.1016/j.bpj.2013.12.044). Fibres skinned under oil are moved into salt solution, and the efflux of 11 cytosolic proteins over time is fitted with a radial diffusion model whose diffusion coefficient depends on time and position. Its method is the one used here on the force rise: fit a time course to diffusion in the measured cross-section. Its numbers are for proteins and do not transfer to small solutes. According to the abstract, the apparent coefficients are very low at the start of efflux and rise with time to within 3.6–12.3 times of the rate in water. Only the abstract was read. The paper raises one point for this project: the creatine kinase added to the solutions is a protein. With the later coefficients it would reach the core in a minute or two; whether it does in these experiments has not been worked out.

### Other caveats
- **Diffusion coefficients** come from intact frog muscle. How these preparations were skinned is not recorded here; if mitochondria and sarcoplasmic reticulum survive, they could take up some phosphate or calcium.
- **Temperature** of the rig is not recorded. Diffusion coefficients change by a few per cent per °C, well inside the ranges used.
- **Force is not concentration.** The rise and fall times bound the exchange time; they do not measure a phosphate time constant.
- **Phosphate binding** inside the preparation is not included. Nothing known suggests it is large.
- **Elliptical cross-section** is an assumption. A rectangle of the same W and T gives time constants 15 to 17 % longer. Whether T was measured as a full thickness, and how, is not known.
- **04/10** has two contractions whose rise times differ by a factor of 1.8.
- The solution recipes (EGTA, creatine phosphate) were taken as in the plan and Beard 2022, not confirmed for the 2026 experiments.

### Next steps
- [ ] Ask the experimenter whether the bath is stirred and how long a transfer takes; it decides between the two ends of the answer.
- [ ] Check what it means for the 11/19 data that its protocols started at 56–85 % of the force plateau, most at 2 mM.
- [ ] The phosphate transient *during* activation (planned as "Pi Stage 0", #56) can reuse the ellipse solver.
- [ ] Estimate how long the added creatine kinase needs to reach the core, with the full text of Carlson et al. 2014.

### Reproduce
```
python Analyses/26-12-07-MetaboliteWashout/scripts/washout.py [path to data/]
```
Python 3.10, numpy, scipy, matplotlib. About 1 min. Reads `data/<prep>/dimensions.md` and `data/<prep>/*Log*.txt` (git-ignored; by default from the main checkout). Writes `results/*.csv` and the three figures; the numbers above are in its printed output.
