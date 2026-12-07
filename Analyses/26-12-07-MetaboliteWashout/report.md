# Is the trabecula free of the last contraction's phosphate after 1, 3 or 5 minutes of rest?

*2026-12-07* · four 2026 preparations (measured width and thickness, contraction logs) and the 2022 mean; diffusion calculation, no cross-bridge model
**Status:** done   **Issue:** #124
**Branch / commit:** `124-metabolite-washout`   **Builds on:** [`PiAccumulation/plan.md`](../PiAccumulation/plan.md) (design only: for a cylinder of guessed radius in a stirred bath, phosphate equilibrates in 1–6 s and builds up by about 1 mM during a contraction)
**Authors:** Claude (AI agent) · **Reviewed by:** — · **Last rewritten:** 2026-12-07 (#124)

## Question
Between contractions the muscle rests for a few minutes in relaxing solution. How fast do phosphate, ATP, creatine phosphate and calcium exchange between the bath and the core of the preparation, and is the phosphate made during one contraction gone before the next one starts?

## Answer
Yes at the 5 min of the protocol; nearly at 3 min; not safely at 1 min. The baths are small and not stirred, so the limit is the solution around the preparation, not the preparation itself.

- **In a bath that does not move at all** (the slow limit), the fraction of the accumulated phosphate (Pi) still in the preparation is:

  | Rest | Three thin preparations (87–111 µm wide) | Wide 11/19 preparation (220 µm) |
  |---|---|---|
  | 1 min | 0.9–1.5 % | 2.6 % |
  | 3 min | 0.3–0.5 % | 0.9 % |
  | 5 min | 0.2–0.3 % | 0.5 % |
  | 5 min, then 1 min in pre-activating solution | 0.002–0.004 % | 0.014 % |

- **In concentration,** the answer depends on how fast phosphate is made. At the ATP consumption measured in rat trabeculae (0.45 mM/s), 5 min leaves at most 0.01 mM and 1 min up to 0.05 mM. At the faster consumption of the cross-bridge model (2.1 mM/s), 5 min leaves at most 0.04 mM and 1 min up to 0.2 mM.
- **With the bath concentration held at the surface** (perfect stirring, the fast limit), Pi leaves with a time constant of 1.0 to 2.1 s and less than 1 % is left after 4 to 9 s. Creatine phosphate, ATP and calcium carried by the EGTA buffer have time constants of 1.1–2.4 s, 1.9–4.2 s and 1.5–3.1 s.
- **Measured check.** After the move back to relaxing solution, force falls within 3 s in all 13 contractions that develop active force. After the move into activating solution, force rises from 20 to 80 % in 0.8–1.5 s in the three thin preparations and in 3.1–6.6 s in the wide 11/19 preparation.
- **The 11/19 preparation,** twice as wide as the others, keeps about three times the fraction of the thinnest one in a bath that does not move, and 1.5 times that of a preparation with the mean dimensions of the lab's 2022 paper (Beard et al. 2022).

**Prediction** (from the issue's Plan): time constants of 1 to 2.5 s → held for a stirred bath (1.0–2.1 s). A fraction of less than 10⁻⁶ of the accumulated phosphate left after 1 min → held for a stirred bath only; in a bath that does not move it is 1–3 %. A force decay of seconds, not tens of seconds → held (about 1 s), but the fall is not a measure of diffusion.

## What it changes
At the protocol's 5 min of rest plus the pre-activating step, phosphate carried over from the previous contraction is not a plausible cause of the force loss between contractions (rundown): less than 0.02 % of it is left. A rest of 1 min would not give that margin in an unstirred bath. The same calculation shows a second effect, outside this question: without stirring, phosphate builds up *during* a contraction to two to five times the stirred value. That belongs to the planned work on phosphate build-up during activation (issue #56, not started). Decision asked: none.

## Key figure
![In a bath that does not move, 0.9-2.6 % of the Pi is left after 1 min and 0.2-0.5 % after 5 min](figures/fig1_pi_left.png)

Solid lines: fraction of the phosphate accumulated during a contraction (14 s in activating solution) that is still in the preparation, in a bath that does not move. Dashed lines: the same with the bath concentration held at the surface.

## Main caveat
The real bath lies between the two limits, and where is not known. The slow limit lets phosphate spread only sideways from the preparation, not along it, and has no convection at all; the transfer itself moves solution past the preparation, which only helps. The numbers also assume that phosphate does not bind inside the preparation.

---

## Details

### Method
**Protocol** (PI's summary of 2026-12-07, a draft still to be confirmed against the lab records). For each contraction the preparation goes through relaxing solution (20 mM EGTA, about 5 min), pre-activating solution (about 0.5 mM EGTA) and activating solution (20 mM calcium–EGTA, about 34 µM free calcium), all at the ATP concentration of that contraction. The baths are small and, as far as the PI knows, not stirred. The logs show the bath change into pre-activating solution about 60 s before activation (the summary says about 2 min) and an activation of 13.7–14.9 s (the summary says about 12 s); the calculation uses the logged 60 s and 14 s.

**Geometry.** The cross-section is an ellipse whose axes are the measured width W and thickness T (experimenter's message of 2026-12-07; stored in `data/<prep>/dimensions.md`). Diffusion along the length is ignored (length 555–837 µm against 78–220 µm across).

| Preparation | W (µm) | T (µm) |
|---|---|---|
| 03/27/2026 | 87 | 78 |
| 04/03/2026 | 93 | 82 |
| 04/10/2026 | 111 | 99 |
| 11/19/2026 | 220 | 91 |
| Beard 2022, mean | 137 | 97 |

**Fast limit: surface held at the bath concentration.** `scripts/washout.py` builds the Laplacian on a grid of one quadrant of the ellipse (64 × 64 cells) and takes all its modes from one eigen-decomposition. On a circle it reproduces the closed-form answers to 0.2 %. The **time constant** quoted is that of the slowest mode. The profile at the end of a contraction is the steady one for uniform production (14 s is 7 to 14 time constants).

**Slow limit: a bath that does not move.** The ellipse sits in solution that extends 5 mm in both directions, with no flux at the far wall. Phosphate diffuses at its lattice rate inside the preparation and at its free-solution rate (800 µm²/s) outside. The calculation follows the protocol: 14 s of uniform production in a bath that starts clean, a move to a clean bath (the phosphate outside the preparation is left behind), 5 min of rest, a move to another clean bath, 60 s. The fraction left is the mean inside the preparation against its value at the end of the contraction. Two checks: with the bath diffusion made 1000 times faster the grid reproduces the fast limit (fraction left after 1 s: 0.478 against 0.479), and after 5 min it agrees with the closed-form limit for a line source (0.52 % for 11/19 in both).

**Diffusion coefficients in the filament lattice** (µm²/s; low, central, high):

| Solute | D | Basis |
|---|---|---|
| Phosphate (Pi) | 200, 300, 600 | central value as in `PiAccumulation/plan.md`; ³¹P NMR in frog muscle found Pi and CrP at about half their rate in water (Yoshizaki et al. 1982, Biophys J 38:209) |
| Creatine phosphate (CrP) | 150, 260, 350 | same NMR work |
| ATP | 100, 150, 250 | frog muscle fibres, about half the rate in water (Kushmerick & Podolsky 1969, Science 166:1297) |
| Ca carried by EGTA | 100, 200, 400 | EGTA and CaEGTA are anions of about ATP's size; no direct measurement |
| Ca without a buffer | 7, 14, 30 | about 50 times slower than in water (Kushmerick & Podolsky 1969); shown for contrast only |

The magnitudes were checked against the abstracts of the two papers; the full texts were not read.

**Force rise and fall.** Each per-contraction log (`*Log*.txt`, 10 ms sampling) is smoothed with a 150 ms median to remove the spikes of the bath change. Runs with less than 10 kPa of active force (relaxed, inhibitor) are left out; 13 contractions remain.
- *Fall:* timed from 80 to 20 % between the level after the last protocol and the relaxed baseline; "complete" is the time to 95 % of the drop, counted from the last moment force is above 90 %, not from the solution change.
- *Rise:* timed from 20 to 80 % between the level before activation and the plateau. The first length protocol starts about 4 s after the rise begins. Where force is still rising by more than 5 % per second in the last second before it, there is no plateau to read: the plateau is then extrapolated with a single exponential fitted from half force on, and the rise is timed against it.
- *Without a fit:* force just before the first protocol is also given against the highest isometric force later in the same contraction. That is an upper limit of the fraction of the plateau reached.

### Results

**Phosphate in a bath that does not move.** Central lattice diffusion coefficient; the low and high values change the fractions by at most 0.1 percentage points, because the solution outside is the limit.

| Preparation | Excess at the end of a contraction (mM per mM/s of production), and against the fast limit | Left after 1 min | 3 min | 5 min | 5 min + 1 min pre-activating |
|---|---|---|---|---|---|
| 03/27 | 2.11 (3.0 ×) | 0.89 % | 0.30 % | 0.18 % | 0.002 % |
| 04/03 | 2.30 (2.9 ×) | 1.00 % | 0.33 % | 0.20 % | 0.002 % |
| 04/10 | 2.99 (2.6 ×) | 1.45 % | 0.48 % | 0.29 % | 0.004 % |
| 11/19 | 3.97 (2.7 ×) | 2.64 % | 0.87 % | 0.52 % | 0.014 % |
| Beard 2022 mean | 3.35 (2.6 ×) | 1.76 % | 0.58 % | 0.35 % | 0.006 % |

- **The decay is slow after the first seconds** (as 1/time): going from 1 to 5 min gains a factor of 5. A move to a fresh bath gains far more, a factor of about 40 to 100 in one minute, because it removes the phosphate that sits around the preparation.
- **In concentration.** The second column turns a production rate into a concentration. At the measured ATPase of rat trabeculae (0.45 mM/s, Ebus & Stienen, as cited in the plan) the excess left is 0.008–0.05 mM after 1 min and 0.002–0.009 mM after 5 min. At the model's turnover (2.1 mM/s) it is 0.04–0.22 mM and 0.008–0.04 mM.
- **During the contraction** the mean excess is 2.0 to 5.1 times that of the fast limit over the range of the lattice diffusion coefficient, and it is still rising at 14 s. With the central coefficient that is 0.9–1.8 mM at 0.45 mM/s and 4.4–8.3 mM at 2.1 mM/s. These are the slow limit, not a prediction; the transient during activation is the subject of #56.

**Fast limit, surface held at the bath concentration.** Time constants (s), central diffusion coefficient; range over the diffusion coefficient in brackets.

| Preparation | Pi | CrP | ATP | Ca via EGTA | Ca, no buffer |
|---|---|---|---|---|---|
| 03/27 | 0.97 (0.49–1.46) | 1.12 (0.83–1.94) | 1.94 (1.17–2.92) | 1.46 (0.73–2.92) | 21 (10–42) |
| 04/03 | 1.09 (0.55–1.64) | 1.26 (0.93–2.18) | 2.18 (1.31–3.27) | 1.64 (0.82–3.27) | 23 (11–47) |
| 04/10 | 1.57 (0.79–2.36) | 1.82 (1.35–3.15) | 3.15 (1.89–4.72) | 2.36 (1.18–4.72) | 34 (16–67) |
| 11/19 | 2.08 (1.04–3.12) | 2.40 (1.79–4.17) | 4.17 (2.50–6.25) | 3.12 (1.56–6.25) | 45 (21–89) |
| Beard 2022 mean | 1.81 (0.91–2.72) | 2.09 (1.55–3.62) | 3.62 (2.17–5.44) | 2.72 (1.36–5.44) | 39 (18–78) |

![Every small solute equilibrates in seconds; the wide 11/19 prep is about 2x slower than 03/27](figures/fig3_time_constants.png)

In this limit Pi is below 1 % after 4.4–9.4 s (14.1 s with the low diffusion coefficient in 11/19), and the fraction left after 1 min is below 10⁻⁸. The mean excess at the end of a contraction is 0.70–1.47 mM per mM/s, twice that in the core. Calcium is the one solute that would be slow on its own (tens of seconds), because it binds to the filaments. With EGTA in the solutions it is carried in and out by the buffer, at the speed of a small anion.

**The width of the 11/19 preparation.** With the surface held, the rate is set mostly by the short axis: 11/19 is 2.1 times slower than 03/27 and 1.15 times slower than the mean 2022 preparation. In a bath that does not move, the fraction left scales with the cross-sectional area, so 11/19 keeps 3.0 times the fraction of 03/27 and 1.5 times that of the 2022 mean. During a contraction it holds about twice the excess phosphate of 03/27 in either limit.

**Measured force rise and fall.**

![Force after the move into activating (top) and relaxing (bottom) solution, against diffusive exchange of a small solute](figures/fig2_force_rise_fall.png)

| Preparation | Contraction | Rise 20–80 % (s) | Force before the first protocol, against the later isometric maximum | Fall 80–20 % (s) | Fall complete after (s) |
|---|---|---|---|---|---|
| 03/27 | 8 mM | 1.23 | 98 % | 0.96 | 1.6 |
| 03/27 | 2 mM | 0.92 | 100 % | 2.12 | 2.9 |
| 03/27 | 8 mM repeat | 1.24 | 98 % | 1.00 | 1.6 |
| 04/03 | 8 mM | 1.17 | 97 % | 1.47 | 2.6 |
| 04/03 | 2 mM | 1.02 | 100 % | 0.69 | 2.0 |
| 04/10 | 2 mM | 1.54 | 100 % | 0.67 | 1.6 |
| 04/10 | 8 mM | 0.84 | 100 % | 1.38 | 2.3 |
| 11/19 | 8 mM conditioning | 4.35 | 87 % | 0.99 | 1.7 |
| 11/19 | 8 mM (3) | 3.27 | 90 % | 1.10 | 2.0 |
| 11/19 | 2 mM (4) | 6.58 | 75 % | 0.86 | 1.5 |
| 11/19 | 8 mM (5) | 3.11 | 90 % | 0.98 | 1.8 |
| 11/19 | 4 mM (6) | 3.58 | 89 % | 0.85 | 1.5 |
| 11/19 | 8 mM (7) | 3.69 | 86 % | 1.04 | 1.9 |

Medians: rise 1.23, 1.10, 1.19 and 3.63 s; fall 1.00, 1.08, 1.02 and 0.98 s. The 11/19 rise times are against an extrapolated plateau. For calcium carried by EGTA the fast limit predicts 0.9–3.5 s (03/27) to 1.8–7.2 s (11/19) for the mean concentration.

- **In the thin preparations the rise is as fast as diffusion allows.** Read as pure diffusion with a held surface, it gives an effective diffusion coefficient for the calcium carrier of 281, 355 and 472 µm²/s (03/27, 04/03, 04/10). The first two are inside the assumed 100–400; the 04/10 value is above it. The reading overestimates the coefficient: the preparation comes from the pre-activating solution with little EGTA, and the activating solution is far above the calcium needed for full force, so force runs ahead of the mean concentration.
- **In the 11/19 preparation the protocols started before force had levelled.** Without a fit, force had reached at most 86–90 % of its later level at 8 and 4 mM ATP, and at most 75 % at 2 mM. The exponential extrapolation puts it lower (76–85 % and 56 %), but that plateau is never observed and the 2 mM value moves between 44 and 61 % with the fit window. The PI's protocol summary treats this preparation as an outlier for the same reason.
- **Why 11/19 is slow is open; slower diffusion in a wider preparation is one reading of three.**
  - *Diffusion:* read as above, the rise gives about 200 µm²/s, and the rise is about 3 times slower than in 03/27 where the size predicts 2.1.
  - *Against diffusion alone:* the rise is twice as slow at 2 mM ATP (6.6 s) as at 8 mM (3.1–4.4 s) in the same preparation. Diffusion of the calcium carrier does not depend on ATP.
  - *Compliance:* the experimenter's readme reports that sarcomere length fell after contractions 1 and 3 and that the muscle was re-lengthened twice. Sarcomeres shortening against compliant ends give a slow creeping rise. The sarcomere-length column of the logs is clipped at 2.500 µm during activation, so the logs cannot settle it.
  - Among the three thin preparations, 04/10 is larger than 03/27 and not slower, so the size effect rests on this one preparation.
- **The fall does not scale with size** (about 1.0 s in every preparation). Force switches off once calcium in the core drops below its threshold, which needs only a part of the exchange; the transfer time or the deactivation of the filaments may also set it. The fall shows that the relaxing solution acts on the core within 2 to 3 s, also without stirring. It does not time the full exchange.

**What the Carlson, Vigoreaux & Maughan paper adds.** The paper the PI remembered is Carlson BE, Vigoreaux JO, Maughan DW (2014), *Diffusion coefficients of endogenous cytosolic proteins from rabbit skinned muscle fibers*, Biophys J 106(4):780–792, [doi:10.1016/j.bpj.2013.12.044](https://doi.org/10.1016/j.bpj.2013.12.044). Fibres skinned under oil are moved into salt solution, and the efflux of 11 cytosolic proteins over time is fitted with a radial diffusion model whose diffusion coefficient depends on time and position. Its method is the one used here on the force rise: fit a time course to diffusion in the measured cross-section. Its numbers are for proteins and do not transfer to small solutes. Only the abstract was read. The paper raises one point for this project: the creatine kinase added to the solutions is a protein, and how long it needs to reach the core has not been worked out. Estimates from the abstract's numbers range from minutes to tens of minutes.

### Other caveats
- **The slow limit is a model of the bath, not a measurement.** Bath volume and shape, how the preparation is moved, and how much solution it carries along are not known. A film of the old solution carried into the next bath is not included.
- **Diffusion coefficients** come from intact frog muscle. How these preparations were skinned is not recorded here; if mitochondria and sarcoplasmic reticulum survive, they could take up some phosphate or calcium.
- **Temperature** of the rig is not recorded. Diffusion coefficients change by a few per cent per °C.
- **Force is not concentration.** The rise time is an upper limit for the arrival of the calcium carrier in the thin preparations; neither rise nor fall measures a phosphate time constant.
- **Phosphate binding** inside the preparation is not included, and the lattice and the bath are given the same solute space.
- **Elliptical cross-section** is an assumption. With a held surface, a rectangle of the same W and T gives time constants 15 to 17 % longer.
- **04/10** has two contractions whose rise times differ by a factor of 1.8.
- The protocol summary is a draft; exact solution compositions and timings are to be confirmed.

### Next steps
- [ ] Ask the experimenter for the bath volume, the exact recipes and the time in pre-activating solution (logs: about 60 s; summary: about 2 min).
- [ ] Check what it means for the 11/19 data that its protocols started below the force plateau, most at 2 mM.
- [ ] The phosphate transient *during* activation ("Pi Stage 0", #56) should use the bath that does not move as its slow limit: two to five times the stirred excess. The solver here can be reused.
- [ ] Estimate how long the added creatine kinase needs to reach the core, with the full text of Carlson et al. 2014.

### Reproduce
```
python Analyses/26-12-07-MetaboliteWashout/scripts/washout.py [path to data/]
```
Python 3.10, numpy, scipy, matplotlib. About 5 min. Reads `data/<prep>/dimensions.md` and `data/<prep>/*Log*.txt` (git-ignored; by default from the main checkout). Writes `results/*.csv` and the three figures; the numbers above are in its printed output.
