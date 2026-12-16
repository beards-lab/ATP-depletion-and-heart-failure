# Does one Q10 of 3.5 hold for every transition rate?

Issue: #132 · 2026-12-16 · Authors: drafted by Claude (AI agent) for Filip Jezek · status: findings, literature only (no model runs)

## Bottom line

**Question.** The host-kinetics analysis (issue #98) made the model 6.5 times faster to take it from the rig (about 22 °C) to 37 °C. That is a Q10 (the factor by which a rate rises per 10 °C) of 3.5, applied to every rate alike. Is that justified?

**Answer: no.** 3.5 is the Q10 of two whole-muscle observables, the rate of tension redevelopment (k_tr) and the ATPase rate, in skinned rat trabeculae at 15–25 °C. It is not the Q10 of the single steps.

1. **Tewari et al. 2016, the lead, did not use one value.** Fitting mouse strips at 17 and 37 °C needed 1.44 for six of the seven cycle rates and 3.03 for the ratchet step alone (their transition from the strongly bound to the force-bearing state). From 22 to 37 °C that is ×1.7 and ×5.3, not ×6.5.
2. **The same group's next paper used a different set**: 3.82 (attachment, weak-to-strong), 2.39 (their reverses) and 6.73 (ratchet, detachment), fitted to rat twitches at 37.5 °C. That is ×7.5, ×3.7 and ×17.5. The two sets disagree by up to a factor of 10.
3. **Direct measurements spread from 1.6 to 6.8 per step**, and the same data that give 3.5 give 2.5 for tension cost (ATPase per unit of tension) and 1.3 for maximum tension. A uniform factor predicts 3.5 and exactly 1.0 for those two, so it is ruled out by the measurement it rests on.
4. **Q10 falls with temperature** (5.5 below 25 °C, 2.7 above 30 °C for one rate in bovine myocardium), so a value measured at 15–25 °C overstates the factor to 37 °C.

![Factor from 22 to 37 °C implied by each published Q10](figures/q10_per_rate.png)

**What it changes.** The ×6.5 stays valid as "k_tr is 6.5 times faster", not as a factor for each rate. The Q10 block per rate group (issue #44) should be calibrated so that the model's own k_tr, ATPase, maximum tension and unloaded velocity show the measured Q10 values; no table of per-step values can be copied in.

**Main caveat.** Only the two Tewari papers and Beard 2022 were read in full. Every other value is from an abstract.

## Method

Literature only. PubMed search, full text from PubMed Central where it is served. For each source: the Q10, what it was measured or fitted on, the temperature range, and whether the full text was read. The factor to 37 °C is Q10^((37 − T)/10), computed by `scripts/q10_factors.py` for T = 20, 22 and 25 °C (the rig is at room temperature, no number recorded; open in issue #43).

Rate names of this model used below: `ka`, `kd` attachment and detachment of the weakly bound state; `k1`, `k_1` weak-to-strong transition and its reverse; `k2` detachment of the strongly bound state (ADP release); `kah`, `kamh` ATP hydrolysis and its reverse; `ksr0`, `kmsr` and related, exchange with the super-relaxed (SRX, switched-off) pool; `k_on` calcium binding to the thin filament; `eta_M` the passive dashpot.

## Results

### 1. What Tewari et al. did

**Tewari, Bugenhagen, Palmer, Beard 2016** (J Mol Cell Cardiol 96:11, [doi](https://doi.org/10.1016/j.yjmcc.2015.02.006); read in full; Table 1 and section *Temperature dependence of XB cycling and muscle force generation*). Skinned strips, small sinusoidal length changes. All rates were identified at 17 °C. The temperature dependence comes from one mouse measured at 17 and 37 °C, with six fitted Q10 values:

| Parameter (their name) | Q10 | Factor 22 → 37 °C | Nearest rate here |
|---|---|---|---|
| attachment k_a, detachment k_d, weak-to-strong k_1, k_−1, un-ratcheting k_−2, final detachment k_3 (one shared value) | 1.44 | 1.7 | `ka`, `kd`, `k1`, `k_1`, `k2` |
| ratcheting k_2 | 3.03 | 5.3 | none (see caveats) |
| stiffness k_stiff,1 / k_stiff,2 | 1.34 / 1.44 | 1.6 / 1.7 | `kstiff1`, `kstiff2` |
| passive dashpot η and its series spring | 1.07 | 1.1 | `eta_M` |
| parallel spring | 1.48 | 1.8 | passive stiffness |

The text says a single shared value "could effectively" represent six rates and that the ratchet step needed its own. So even the simplest description that fitted the data was not uniform, and the shared value is far below 3.5.

**Tewari, Bugenhagen, Vinnakota, Rice, Janssen, Beard 2016** (J Mol Cell Cardiol 94:162, [doi](https://doi.org/10.1016/j.yjmcc.2016.04.003); read in full; Table B.1 and Appendix H). The rat rates at 17 °C of the first paper were carried to 37.5 °C by Q10 values fitted to intact rat twitches (Janssen data):

| Parameter | Q10 | Factor 22 → 37 °C | Source given |
|---|---|---|---|
| k_a, k_1 | 3.82 | 7.5 | fitted |
| k_d, k_−1 | 2.39 | 3.7 | fitted |
| k_2, k_3 | 6.73 | 17.5 | fitted |
| stiffnesses | 1.34, 1.44 | 1.6, 1.7 | first paper |
| Ca binding / release at troponin | 1.5 / 1.3 | 1.8 / 1.5 | Rice et al. 2008 |
| non-permissive ↔ permissive switch | 1.6 | 2.0 | Rice et al. 2008 |

With these per-step values the model's own k_tr came out with a Q10 of 2.75 between 27 and 37 °C (Appendix H), inside the 1.9–2.8 the authors quote from Milani-Nejad et al. A set with steps at 2.4, 3.8 and 6.7 therefore shows one apparent value near 2.8. This is the pattern to copy: per-step values chosen so that the observable comes out right.

The two papers cannot both be right about the steps (1.44 against 3.82 for attachment, 1.44 against 6.73 for detachment). The second set also absorbs the step from skinned strips to intact muscle, so it is a bridging factor more than a temperature coefficient.

### 2. Measurements from other laboratories

| What | Q10 | Preparation, range | Source | Read |
|---|---|---|---|---|
| k_tr and Ca-activated ATPase, saturating Ca | ≈3.5 | skinned rat trabeculae, 15–25 °C | de Tombe and Stienen 2007, [doi](https://doi.org/10.1113/jphysiol.2007.138693) | abstract |
| tension cost (ATPase per tension) | ≈2.5 | same | same | abstract |
| maximum tension | ≈1.3 | same | same | abstract |
| k_tr at about 5 % activation | as tension cost | same | same | abstract |
| maximum tension | ≈1.4 | skinned bovine myocardium, 5–40 °C | Fujita and Kawai 2002, [doi](https://doi.org/10.1113/jphysiol.2001.013220) | abstract |
| rate of the delayed tension phase (2πb) | 3.8 | same | same | abstract |
| rate of quick recovery (2πc) | 5.5 at ≤25 °C, 2.7 at ≥30 °C | same | same | abstract |
| force-generation step, forward / reverse | 6.7 / 2.5 | rabbit soleus (slow myosin), 20–37 °C | Wang and Kawai 2001, [doi](https://doi.org/10.1111/j.1469-7793.2001.0219j.x) | abstract |
| detachment step and ATP isomerisation, both directions | 3–4 | same | same | abstract |
| force-generation step, forward / reverse | 6.8 / 1.6 | rabbit psoas, 5–30 °C | Zhao and Kawai 1994, [doi](https://doi.org/10.1016/S0006-3495(94)80638-1) | abstract |
| detachment step, forward / reverse | 2.6 / 3.0 | same | same | abstract |
| ATP and ADP binding constants | fall on warming (5–20 °C), then flat | same | same | abstract |
| k_tr | ≈2.8 | intact human trabeculae, 27–37 °C | Milani-Nejad et al. 2015 | not re-read; from `Analyses/HumanizeXB/literature_log.md` |
| unloaded shortening velocity | 4.6 | intact rat trabeculae, 18–33 °C | de Tombe and ter Keurs 1990 | not re-read; abstract only in the earlier notes |

Three points follow.

- **The 3.5 source itself excludes a uniform factor.** If every rate scales by the same factor, the model at 37 °C is the same model on a faster clock: maximum tension does not change (Q10 exactly 1.0) and tension cost scales like ATPase (3.5). Measured: 1.3 and 2.5. From 22 to 37 °C the measured tension rises by about ×1.5, which a uniform factor cannot give.
- **In the two-state reading the forward step is steeper than the reverse.** With k_tr = f + g and tension cost ∝ g (the interpretation in the de Tombe abstract), g has 2.5 and f about 1.3 × 3.5 ≈ 4.5 (my arithmetic, not a published number). Kawai's step-resolved values agree in direction: force generation 6.7–6.8, its reverse 1.6–2.5. The first Tewari set (attachment 1.44) is the outlier here; the second (3.82 against 2.39) agrees.
- **Q10 falls with temperature.** 2πc drops from 5.5 to 2.7 across 25–30 °C; k_tr has 3.5 at 15–25 °C (rat, skinned) and 2.8 at 27–37 °C (human, intact). Raising 3.5 to the power 1.5 for 22 → 37 °C is an upper estimate.

### 3. Rate groups of this model

| Group | Rates here | Q10 found | Does 3.5 hold? |
|---|---|---|---|
| Attachment, weak-to-strong (force generation) | `ka`, `k1` | 1.44 (Tewari mouse), 3.82 (Tewari rat), 6.7–6.8 (Kawai, skeletal), ≈4.5 inferred | Not established. Spread ×1.7 to ×17 from 22 °C; most evidence above 3.5 |
| Reverse steps | `kd`, `k_1` | 1.44, 2.39, 1.6–2.5 | No. Below 3.5 in every source |
| Detachment, ADP release | `k2` | 1.44, 6.73, 2.6–4, tension cost 2.5; 3.4–4 from the activation energy of ADP release (earlier log, not re-read) | Roughly, 2.5–4, if the two Tewari values are set aside |
| ATP hydrolysis | `kah`, `kamh` | not measured in any source found | Unknown |
| ATP binding | ATP gates | only the binding equilibrium is reported: it falls or stays flat on warming (Zhao and Kawai). No rate | Unknown for the rate; no support for 3.5 |
| Thin filament | `k_on` and the gate | 1.3–1.6 (Rice 2008 constants, used unchanged by Tewari) | No. ×1.5–2.0, not ×6.5 |
| SRX exchange | `ksr0`, `kmsr`, … | no rate measured. The balance shifts: cooling releases motors from the switched-off state in rat trabeculae (Ovejero et al. 2022, [doi](https://doi.org/10.1085/jgp.202113029), abstract) | Not a Q10 question. Warming to 37 °C should enlarge the SRX pool |
| Passive viscosity | `eta_M` | 1.07 (Tewari mouse) | No. Essentially temperature-independent |

## Against the acceptance criteria

| Criterion | Result |
|---|---|
| A Q10 or "not measured" per rate group, each traced to a source that was read, abstract-only marked | **Met with a limit**: section 3 covers all seven groups plus hydrolysis. Full text read for three papers; seven sources are abstract only or not re-read and are marked |
| For which groups 3.5 holds, with the factor from 22 to 37 °C | **Met**: section 3 and the figure. It holds roughly for detachment, for none of the others |
| What Tewari 2016 did, with values | **Met**: section 1, both papers |
| Report and index row | **Met** |

## Consequences for the host-kinetics result

That analysis found that on the host's beat only the seven cycle rates matter, and that scaling them alone needs ×8–10 to carry half the host's stress, against ×5.5–6.5 when the thin filament is scaled with them. The thin-filament factor supported here is ×1.5–2.0. So the cycle-only number is the relevant one, and ×8–10 is above what k_tr gives (×4.7–6.5) but inside the per-step range for the forward steps. Whether a non-uniform set reaches the criterion at a k_tr factor of 4.7–6.5 was not run.

## Caveats

- **Abstract-only sources.** The Q10 values of de Tombe, Kawai and co-workers and Ovejero are quoted from abstracts; tables and error bars were not seen. PubMed Central serves no full text for these.
- **Fitted is not measured.** Both Tewari sets are model fits; the first to one mouse at two temperatures.
- **The step names do not map one to one.** Tewari's model has three attached states and a ratchet step; this model's two-state configuration folds ratchet and detachment into `k2`. Kawai's scheme is different again. The "nearest rate here" column is my mapping.
- **Species.** The only mouse values are Tewari's. Step-resolved measurements are rabbit skeletal and bovine cardiac (β-myosin); the rig is mouse (α-myosin).
- **Beard et al. 2022** ([doi](https://doi.org/10.1016/j.bpj.2022.07.029), read in full, without its appendix) gives no rig temperature: only "low temperature" among the limitations. It does not help issue #43.

## Next steps

- Build the Q10 block (issue #44) with four groups (forward cycle steps, reverse steps, detachment, thin filament) and calibrate it on four numbers: Q10 of k_tr 3.5 at 15–25 °C and 2.8 at 27–37 °C, ATPase 3.5, maximum tension 1.3, unloaded velocity 4.6.
- Re-run the host beat with a non-uniform set (forward ×7.5, reverse ×3.7, detachment ×4–6, thin filament ×1.8).
- Read de Tombe and Stienen 2007 and Fujita and Kawai 2002 in full (library access) before any value enters the manuscript.

## Reproduce

```
python Analyses/26-12-16-Q10PerRate/scripts/q10_factors.py   # prints the factor table, writes figures/q10_per_rate.png
```
