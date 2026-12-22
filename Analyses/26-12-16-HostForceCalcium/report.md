# Calcium against force in the TriSeg host's sarcomere, and whether it can put the beat on a force–velocity axis

Issue: #133 · 2026-12-16 · Authors: drafted by Claude (AI agent) for Filip Ježek · Status: findings, nothing refitted · Last rewritten: 2026-12-22

## Bottom line

**Question.** The measured force–velocity curve is taken at saturating calcium. The beat of the host heart model (`beards-lab/Multiscale-Hx-P21-Model`, a TriSeg heart of a 21-day-old rat with its own moment cross-bridge model) runs on a short calcium pulse. Can the host sarcomere's steady force–calcium relation convert the beat's force into "share of the force available", so that the beat and the measured curve sit on one axis?

**Answer.** The steady relation is clean, but it cannot be used for that. The beat never comes near it.

- Steady force against calcium (fit Nx51, 2.2 µm, in-vivo metabolites): half force at **pCa 5.88** (1.33 µM), Hill coefficient **4.6**, shifting **0.29 pCa per µm** of sarcomere length.
- The beat's peak calcium (2.16 µM) would support **89 %** of the saturating force if it were held. The LV wall reaches **15 %**: its force peaks 21 ms after calcium, when only 29 % of the thin filament is switched on.
- Divided by the steady force at each instant's calcium, the LV ejection force runs from 0.62 down to 0.14 and is up to **0.77** away from the host's own force–velocity curve. That is the "no" of the plan.
- Divided instead by the steady force at each instant's **thin-filament activation**, it is **0.48–0.52 over the whole ejection, from 1.4 to 13.8 muscle lengths per second**.

![LV beat against three reference forces](figures/beat_normalised.png)

**What it changes.** The beat's points can be put on a force–velocity axis only with the model's activation state as the reference, not with calcium. On that axis the host's ejection has no force–velocity dependence at all, while Baker's trabeculae are down to 6 % at 5 ML/s. The gap between measured and required force–velocity is therefore not an activation artefact. Decision asked: use the activation-state normaliser in the host-demand analysis (#129, which plans to normalise by activation).

**Main caveat.** The activation-state reference assumes cross-bridges and the super-relaxed pool are in steady state with the thin filament. They are not; that is the remaining factor 0.5.

## Method

- **Model.** The host's stand-alone sarcomere file, called unchanged with the values of TriSeg fit Nx51, through the wrapper built for the isolated-sarcomere analysis (#130, which showed it reproduces the LV wall's stress to 0.4 %).
- **Steady force–calcium.** Calcium clamped, sarcomere length fixed, run 5 s (force changes below 10⁻⁸ over the last second). Grid: 30 calcium levels from pCa 7.0 to 4.5 (the host's own `RUN_force_Ca.m` grid), six lengths from 1.8 to 2.3 µm, two metabolite sets: in-vivo (ATP 8, ADP 0.05, phosphate 1.3 mM, as the beat) and bench (ATP 8 mM, no ADP, no phosphate, as the measured curves). Hill curve fitted to force over its value at pCa 4.5.
- **Beat.** Each wall's stored length and the host's calcium transient replayed for 10 beats, last beat used. "Ejection" is the interval where the wall shortens faster than 10 % of its peak velocity (LV 19–34 ms).
- **Three reference forces** for the wall's cross-bridge stress: (a) the saturating steady force at the instant's length; (b) the steady force at the instant's calcium and length; (c) the steady force at the instant's thin-filament state. For (c) the model's state `N` (the switched-off share of the thin filament) is looked up on the steady grid at the instant's length; no extra simulation.
- **Force** is cross-bridge stress in kPa. Velocity is sarcomere shortening in muscle lengths per second (ML/s; 1 ML = 2.0 µm).

## Results

### The steady relation

| Sarcomere length (µm) | 1.8 | 1.9 | 2.0 | 2.1 | 2.2 | 2.3 |
|---|---|---|---|---|---|---|
| Saturating force, in-vivo metabolites (kPa) | 116 | 130 | 143 | 157 | 171 | 184 |
| pCa at half force, in-vivo | 5.76 | 5.79 | 5.82 | 5.85 | 5.88 | 5.90 |
| Hill coefficient, in-vivo | 4.67 | 4.58 | 4.54 | 4.55 | 4.57 | 4.59 |
| Saturating force, bench metabolites (kPa) | 147 | 163 | 180 | 196 | 212 | 228 |
| pCa at half force, bench | 5.93 | 5.97 | 6.00 | 6.03 | 6.06 | 6.08 |
| Hill coefficient, bench | 4.73 | 4.70 | 4.65 | 4.60 | 4.54 | 4.47 |

![Steady force against calcium](figures/force_pCa.png)

- The curve is steep and nearly the same shape at every length. Length moves it in two ways: the plateau grows in proportion to filament overlap, and half-activation shifts by 0.29 pCa per µm.
- The in-vivo metabolites (ADP and phosphate present) lower the plateau to 81 % of the bench value and shift half-activation by 0.18 pCa to higher calcium. A force–calcium curve measured on the bench is not the one the beat runs on.
- Check against the earlier isolated-sarcomere runs: at 10 µM and 2.0 µm, bench metabolites, both give 178.3 kPa; pCa 4.5 gives 0.7 % more.
- At diastolic calcium (0.16 µM) the steady force is 0.5 % of saturating.

### The beat does not follow it

| Wall | Steady force at peak calcium, share of saturating | Wall's peak stress | Force peak after calcium peak | Thin filament switched on, at most |
|---|---|---|---|---|
| LV | 158 kPa, 89 % | 24.3 kPa | 21 ms | 30 % (steady: 88 %) |
| Septum | 89 kPa, 77 % | 8.6 kPa | 26 ms | 12 % (steady: 76 %) |
| RV | 144 kPa, 87 % | 21.5 kPa | 23 ms | 26 % (steady: 87 %) |

- Calcium is above half its amplitude for 33 ms of the 185 ms beat. The thin filament needs longer than that to switch on, so it never reaches the level the calcium would support.
- Even with the length held at 2.0 µm, the twitch reaches 28 kPa, 23 % of the steady force at peak calcium, and peaks 37 ms after calcium.
- Plotted as force against calcium, each wall draws a wide loop around the steady curve: below it by a factor of about 4 or more while calcium is above 1.5 µM, above it once calcium has fallen.

![Force against calcium over the beat](figures/force_calcium_loop.png)

### Which reference puts ejection on a force–velocity axis

LV wall at its fastest (13.8 ML/s, 24.5 ms; calcium 1.64 µM, stress 24.2 kPa):

| Reference force | Value (kPa) | Stress / reference | Over the whole ejection |
|---|---|---|---|
| (a) saturating | 163 | 0.15 | 0.12–0.15 |
| (b) steady at the instant's calcium | 118 | 0.20 | 0.14–0.62 |
| (c) steady at the instant's thin-filament state | 48 | 0.50 | 0.48–0.52 |
| Host's own force–velocity curve at 13.8 ML/s | | 0.53 | |

- With (b) the ratio changes more than fourfold over ejection for a reason that has nothing to do with velocity: the reference collapses as calcium falls while the force lags. This reference would invent a force–velocity relation.
- With (c) the ratio is constant within ±0.02 across a tenfold range of velocity. Septum: 0.56–0.63, RV: 0.52–0.62.
- So in the host's beat, force is set by activation alone. This agrees with the isolated-sarcomere analysis, where the shortening wall kept 94 % of the stress of the same twitch with the length held.

## What this means for the force–velocity comparison

- The measured curve (Baker, 8 mM ATP) falls to 32 % of isometric force at 2 ML/s and 6 % at 5 ML/s. The host's ejection, on the only reference that removes activation, stays at one level up to 13.8 ML/s. No choice of calcium normalisation brings the two together.
- The factor 0.5 of reference (c) is not a velocity effect either: it is there at the slowest ejection velocity. It is what attachment and recruitment from the super-relaxed pool still lag behind the thin filament.
- For the host-demand analysis the practical rule is: divide by a reference built from the model's activation state, or use a length-held twitch with the same calcium, and never by the steady force–calcium curve.

## Caveats

- One fit (Nx51) and its stored beat. The steady relation was not compared with a measured force–pCa curve; no value for P21 rat is cited in this repository.
- The host runs at in-vivo rates; Baker's data are from the rig at an unrecorded temperature, a different species and age. This affects the comparison with Baker's points, not the result on the references.
- Reference (c) reads one state of one model. It cannot be applied to data, where the thin-filament state is not observed.

## Next steps

- Use reference (c), or the length-held twitch, for the activation normalisation in the host-demand analysis (#129).
- Ask whether a 33 ms calcium pulse that switches on 30 % of the thin filament is a property of the P21 fit worth keeping, since our model's calcium gate would have to live with the same pulse.

## Reproduce

`scripts/RunHostForceCalcium.m` (26 s) writes `results/forceCalcium.mat` and its log; `scripts/PlotHostForceCalcium.m` writes the figures and `results/forceCalcium_derived_log.txt`. Both need the host checkout next to this repository and `results/hostSarcomere.mat`, `results/ours.mat` of `Analyses/26-12-15-HostSarcomereAlone` (its two run scripts).

The five headline numbers of the plan, with their tolerances and the log lines they are read from, are in `headline.csv`.
