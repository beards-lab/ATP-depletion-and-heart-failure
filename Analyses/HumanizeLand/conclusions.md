# Humanizing the cross-bridge model against Land-in-T-World, and what compliant posts do to a twitch

**Status:** 2026-10-26. Branch `claude/humanize-xb-model-231445`. Builds on `Analyses/HumanizeXB` (literature
ratios, `human_v0_seed`), `Analyses/HumanTwitch` (EHT twitch fits) and `Analyses/TWorldCoupling` (T-World as a
Ca source). New literature: [`literature_extension.md`](literature_extension.md) (Land 2017, Margara 2021,
T-World, MUSICO, Patel 2023, Pi/lattice effects). Figures: [`results/humanize_land.png`](results/humanize_land.png),
[`results/compliance_posts.png`](results/compliance_posts.png). Tables: `results/summary.csv`,
`results/sweep_uniform.csv`, `results/compliance_posts.csv`.

## 1. Short answer

1. **The plan is half right.** Land-in-T-World is a sound target for *isometric 37 °C twitch timing, twitch
   amplitude relative to Tmax and the force–Ca curve*. These are the only things it was calibrated on: human
   trabecula twitches (Pieske 1996, Mulieri 1992, Rossman 2004) and one Ca transient. It is **not** a human
   cross-bridge model. Its k_tr (32 s⁻¹), force–velocity (nearly linear, Vmax ≈ 4.8 ML/s) and step responses
   are Land's skinned 37 °C structure time-compressed by fitted factors. ν was chosen from ejection fraction,
   and T-World's later changes (ν 10.16, μ 3.94, Tref 80, koff, ca50) come without published targets. The
   human k_tr measured at 37 °C is **15–18 s⁻¹**, so Land's is ~1.8× too fast (literature_extension §2).
2. **"Tune only what differs in human" must include temperature.** Land is a 37 °C model, while ours sits at
   the (unrecorded, ~22 °C) rig temperature. A Q10 of 3–3.5 gives ×4–7 on every rate, more than the isoform
   effect (×0.1). Against Land the two are inseparable: the fit returns *net* factors (isoform × temperature),
   and the split needs a Q10 prior. Do not also apply Land's skinned→intact μ/ν step: that counts temperature
   twice.
3. **The thin filament is not the problem.** With Land's human thin filament ported into our model
   (`CaModel = 'land'`), the **rodent** core already reproduces Land's force–Ca curve (pCa50 6.26 vs 6.31,
   nH 2.47 vs 2.46) and its twitch-to-Tmax fraction (0.26 vs 0.27) with no tuning. Everything that differs is
   cross-bridge *speed*.
4. **Land cannot be matched with one speed, and the measured human k_tr picks a side.** Slowing all eight
   cycle rates uniformly by **×0.2** reproduces Land's twitch (TTP 165, RT50 128, RT90 276 vs 165/131/274 ms),
   but k_tr is then 11 s⁻¹. Land's own k_tr of 30 needs ×0.55, and then the twitch peaks at 130 ms. Anchoring
   k_tr at the measured **18 s⁻¹** (fit `g4_valid`) gives TTP 145 / RT50 115 / RT90 244 ms. That is shorter than
   Land's TTP but **inside the human trabecula data Land itself was calibrated on** (TTP 157–165, RT50 116–117 ms).
5. **The validated-human set is `params/human_land_g4valid.m`**: rodent `robust1_seed` × **ka,kd 0.57;
   k2,k_2 0.34; k1,k_1 0.38; kah,kamh 0.36**, with Land's thin filament. Only two directions are identified:
   detachment (k2, singular value 2.9) and attachment (ka, 0.32). The power-stroke and hydrolysis groups are
   not (0.004), so their factors are placeholders at the prior. Divided by a 22→37 °C Q10 factor (×6.5),
   detachment comes to ×0.05 and attachment ×0.09. That agrees with the literature β/α ratios (ADP release
   ×0.07–0.1, attachment ×0.1–0.18, k_tr ×0.10 from Patel 2023).
6. **Fitting Land's k_tr and FV as well (fit `g4`) pushes the model to unphysiological places.** k1 runs to its
   ×20 bound and kah/ka move *up* (×2.1, ×1.2), opposite to every isoform datum, to imitate a linear FV. The
   twitch still ends 2.6× worse than `g4_valid`.
7. **Compliant posts matter as much as the isoform question for any EHT twitch.** If the posts let the tissue
   shorten ~1–3 % at the twitch peak, peak force drops 10–43 %, RT50 shortens by 2–26 ms and RT90 by 14–45 ms,
   while TTP barely moves. **No isometric rate change reproduces that shape.** An isometric model fitted to it
   infers cross-bridge rates **×1.3–1.5 too fast** and leaves 2–7 % rms misfit for the thin filament and series
   element to absorb. That is consistent with every EHT fit in `HumanTwitch` wanting a series element
   ×0.44–0.78 softer. (§5)

## 2. What was built

| piece | where | notes |
|---|---|---|
| Land's thin filament in our model | `CaModel = 'land'` in `Model/calciumActivation.m`, constants `land_*` in `getParams` | TnC Ca binding + cooperative tropomyosin block exactly as T-World's `getContractionLand` (intact mode). Land's XW+XS is replaced by our attached fraction; ca50 is length-dependent through `land_beta1` with λ = SL/`land_SLref` |
| compliant boundary | `params.c_post` (µm of SL per kPa), `c_post_t0` in `dPUdT_CombinedTransitions` | linear spring in series with the series element, solved exactly per RHS call: `vel = (vel_cmd + c·F'·velHS)/(1 + c·F')`. Default 0 |
| standalone Land | `landModel.m`, `landParams.m` | reproduces T-World's own Land tension over the 1 Hz beat to **0.005 kPa** |
| protocol battery | `protocolSpec.m`, `landProtocols.m`, `xbProtocols.m` | force–pCa, k_tr (reset at max Ca), 1 Hz twitch with T-World Ca (`CaInput 'tworld'`, coupling `'signal'`), FV after 0.1 ML of shortening; identical rules on both models |
| fits | `fitLand.m` (`base`, `prior`, `g4`, `g4_valid`; `g4_twonly` defined but its run died of out-of-memory on the shared box, and the uniform sweep answers the same question), `runFitBatch.m` | four group factors on log scale, lsqnonlin, parallel Jacobian; the force–pCa block is evaluated at the end only (it matches before any fit) |
| sweeps | `SweepUniform.m`, `CompliancePosts.m`, `MakeFigures.m` | |

The default model is unchanged: with `CaModel 'none'` and with `'twoState'` the RHS is byte-identical to HEAD
(max |Δ| = 0 on two time points).

## 3. Land reference vs the cross-bridge model

Land intact (T-World constants), λ = 1, T-World endocardial 1 Hz Ca:

| | Fmax (kPa) | pCa50 | nH | k_tr (s⁻¹) | TTP | RT50 | RT90 (ms) | twitch/Fmax | F/F0 at 1 ML/s | ATP use/head (s⁻¹) | cost |
|---|---|---|---|---|---|---|---|---|---|---|---|
| **Land (T-World)** | 71.5 | 6.31 | 2.46 | 30.3 | 165 | 131 | 274 | 0.27 | 0.77 | (5.9, Land) | – |
| rodent incumbent | 56.7 | 6.26 | 2.47 | 56.0 | 125 | 100 | 222 | 0.26 | 0.52 | 14.9 | 0.406 |
| literature prior (β/α × Q10 6.5) | 58.4 | 6.26 | 2.45 | 37.2 | 130 | 103 | 227 | 0.26 | 0.39 | 10.4 | 0.070 |
| fit g4 (Land k_tr + FV ×0.3) | 78.2 | 6.29 | 2.53 | 30.2 | 135 | 103 | 225 | 0.29 | 0.48 | 13.7 | 0.021 |
| **fit g4_valid** (twitch + force–Ca + human k_tr 18) | 69.5 | 6.30 | 2.50 | **17.9** | 145 | 115 | 244 | 0.28 | 0.21 | 6.2 | 0.0056 |
| human data, 37 °C (literature_extension §3) | – | – | – | 15–18 | 157–165 | 116–117 | (RT95 334) | 0.25–0.3 | – | ~4 | – |

Uniform factor on all eight cycle rates (`results/sweep_uniform.csv`):

| factor | 0.03 | 0.1 | 0.2 | 0.35 | 0.6 | 1 |
|---|---|---|---|---|---|---|
| k_tr (s⁻¹) | 3.3 | 5.8 | 11.3 | 20.0 | 34.3 | 56.0 |
| TTP / RT50 / RT90 (ms) | 250/301/631 | 190/173/386 | **165/128/276** | 145/112/242 | 130/106/231 | 125/100/222 |
| twitch / Fmax | 0.08 | 0.17 | 0.22 | 0.25 | 0.26 | 0.26 |

Reading it:

- The F–Ca curve and twitch fraction are set by the thin filament. They move < 1 % across every core tested,
  so they validate the port and constrain nothing about the cross-bridges.
- Land's own internal pairing (k_tr 30 with TTP 165) is not reachable by our model at any speed. Our model's
  twitch tracks the gate quickly, while Land's force waits on the slow W→S step (k_ws 15.8 s⁻¹). Since Land's
  k_tr is the uncalibrated half of that pair, the defensible choice is to keep Land's twitch only as a
  check and take k_tr from human data. That is `g4_valid`.
- `g4_valid` FV is strongly curved (F/F0 0.21 at 1 ML/s). That is in the direction the literature expects
  for β-myosin (a/P0 ≤ 0.1), but no human 37 °C FV exists to score it. Land's near-linear FV is not one.
- Identifiability of `g4_valid` (Jacobian singular values 2.9, 0.32, 0.0043, 0.0038): the first is ~k2 alone,
  the second ~ka. Power stroke (k1,k_1) and hydrolysis (kah,kamh) are unconstrained by twitch + k_tr. If they
  are to differ from the prior, that has to come from human ATPase/tension cost (≈ 4 s⁻¹ per head at 37 °C;
  the set gives 6.2) or Pi-jump data, not from Land.

## 4. Does the thinking make sense? Point by point

| assumption | verdict | why |
|---|---|---|
| T-World/Land is a validated human contraction model | **only for the isometric twitch and Ca sensitivity** | calibrated on 37 °C trabecula twitches (TTP, RT50, RT95, amplitude) and one Ca transient. k_tr, FV, steps: never compared to data, and its k_tr is 1.8× the measured human value |
| fitting our XB to Land gives a validated human XB | **partly** | a fit to Land's twitch + force–Ca with k_tr anchored to human data is defensible (`g4_valid`). Fitting Land's k_tr/FV (`g4`) drives parameters opposite to the isoform data |
| tune only the parameters known to differ in human | **sound in spirit, but the list must include temperature** | Land is 37 °C. Isoform and temperature act on the same rates, so only net factors are identifiable. Stiffness, step, force scale, SRX, passive: correctly left alone. Twitch + k_tr identify only 2 of the 4 isoform groups |
| our thin filament can stay | **no, use Land's** | ours was never calibrated (HumanTwitch §2). With Land's ported in, the force–Ca curve matches without tuning, which removes the main confounder |
| intact vs skinned | **mostly temperature, plus small Pi/ADP/lattice terms** | Pi 1 mM ≈ −5 % force, +8 % k_tr (smaller in β); Kawai: skinning per se does not change XB rates; our model has Pi = ADP = 0 |
| the twitch boundary is isometric | **not for EHTs on posts** | see §5 |

## 5. Finite stiffness of the twitch setup (EHT posts)

The post stiffness estimate from the earlier analysis was not in any committed file or session transcript
I could find, so the sweep is parametrised by **ε = nominal tissue shortening at the isometric twitch peak**:

```
ε = F_peak / (k_post · L_tissue)      (one deflecting post; with two equal posts use k_post/2)
c_post = ε · SL0 / F_peak,iso         (µm of SL per kPa, model units; F_peak,iso = 17.9 kPa here)
```

so a measured k_post (µN/µm), the tissue rest length L (µm) and the peak twitch force (µN) give ε directly.
Model: `g4_valid` core, Land thin filament with its length-dependent ca50, T-World 1 Hz Ca, posts engaged
after diastolic settling (the deflection is referenced to diastolic force, SL = 2.2 µm in diastole).

| nominal ε | actual shortening at peak | peak force (rel. isometric) | TTP | RT50 | RT90 (ms) | best isometric rate factor | shape misfit left |
|---|---|---|---|---|---|---|---|
| 0 (isometric) | 0 | 1.00 | 145 | 116 | 245 | 1 | – |
| 1 % | 0.9 % | 0.90 | 135 | 114 | 231 | ×1.38 | 1.7 % |
| 2 % | 1.6 % | 0.79 | 140 | 104 | 219 | ×1.47 | 2.8 % |
| 5 % | 2.8 % | 0.57 | 150 | 90 | 200 | ×1.42 | 4.9 % |
| 10 % | 3.9 % | 0.39 | 160 | 82 | 180 | ×1.28 | 6.2 % |
| 20 % | 4.9 % | 0.25 | 165 | 83 | 157 | ×1.13 | 7.1 % |
| 10 %, no length-dep. ca50 | 4.5 % | 0.45 | 175 | 84 | 151 | ×0.92 | 7.2 % |

- **Force:** the loss is large because shortening at ~0.2–0.4 ML/s already costs a lot on the (steep, slow)
  human FV. Length-dependent activation adds a further ~13 % at ε = 10 % (0.39 vs 0.45).
- **Shape:** the twitch becomes flat-topped (near-isotonic while the posts deflect) and then **drops abruptly**
  when Ca falls and the posts re-lengthen the tissue. This is load-dependent relaxation. RT50 and RT90 shorten,
  TTP is unchanged or later. An isometric twitch can be made faster or slower, but not this shape: the best
  uniform rate factor is ×1.3–1.5 (too fast) and still misses by 2–7 % rms. The EHT fits reached 0.3–0.8 %
  only because the thin filament and the series element were free. So **part of what `HumanTwitch` attributed
  to thin-filament kinetics and a "softer series element" is probably post compliance**, and its identified
  cycle-rate factor (net ×0.45) is likely biased fast.
- **Caveat on magnitude:** the shortening-induced deactivation in this model runs through rodent-calibrated
  mechanisms (registration-availability gate driven by shortening velocity, FV shape, overlap). None of them
  was humanized, because there is no human FV/shortening dataset to do it with. Read the size of the effect as
  model-dependent, its sign and shape as robust.
- **What to do with it:** put the measured post stiffness into `c_post` (formula above) in `simHumanTwitch` and
  refit the EHT tiers. Fitting with `c_post` fixed from geometry removes one confounder for free, and it also
  makes the EHT force amplitude interpretable.

### 5.1 The actual case: Plate 6 control EHT on "12x" posts, k_post = 1.92 N/m (`PostsEHT.m`)

Peak twitch force 429 µN (wells 359–503) on 1.92 µN/µm gives a **post deflection of 223 µm** (187–262 µm
across wells). It is a measurement-level fact, independent of the model. The tissue length between the posts
is not documented (Curi Bio publishes no casting-plate geometry that I could read), so 4–8 mm brackets it:

| L (mm) | shortening at peak | force the tissue would make isometrically | rms vs data (isometric fit: 0.77 %) | TTP / RT50 / RT90 (ms; data 230 / 152 / 243) |
|---|---|---|---|---|
| 4 | **5.3 %** | +26 % (541 µN) | 8.1 % | 200 / 153 / 247 |
| 6 | **3.8 %** | +13 % (484 µN) | 9.6 % | 200 / 135 / 247 |
| 8 | **2.7 %** | +7 % (459 µN) | 8.6 % | 190 / 155 / 263 |

Model: the isometric EHT fit `t1_isoT` (Analyses/HumanTwitch, rms 0.77 %) with the posts added as `c_post =
σ·SL0/(k_post·L)`, σ re-solved and iterated to self-consistency (3 iterations; model peak deflection =
F_peak/k_post). [`results/posts_eht.png`](results/posts_eht.png), `results/posts_eht.csv`.

- **The induced discrepancy is ~10× the fit's own error.** The rms goes from 0.77 % to 8–10 % of peak. Locally
  the model with posts is 17 % of peak *above* the isometric fit during the rise (~90 ms) and up to 34 % *below*
  it at ~350 ms. TTP moves 30–50 ms earlier, because force plateaus while the posts deflect.
- **The data do not show the model's auxotonic signature.** The measured relaxation is smooth. With the posts,
  the model plateaus and then collapses abruptly when Ca falls and the posts re-stretch the tissue. Either the
  isometric-fitted parameters absorbed the compliance (thin filament, k_on/k_off/K_coop and the core rates were
  all free), or the model's response to re-lengthening during relaxation (rodent-calibrated detachment under
  stretch, registration gate) is too abrupt for this tissue. A refit with `c_post` fixed tells which. If it
  cannot get back near 0.8 %, it is the second.
- **Force:** the tissue is producing 7–26 % less force than it would isometrically. That matters for any
  absolute-force or drug-effect comparison: a drug that changes the twitch amplitude also changes the shortening,
  so % changes on compliant posts are not % changes of isometric force.

### 5.2 The same posts on the mouse baseline with the Rice Ca transient: [posts_report.md](posts_report.md)

This is a preliminary magnitude test (`MousePostsRice.m`). The model is `ExampleHighATP` with `twoState` and Rice 2008 at 1 Hz, SL 2.0 µm.

- The posts let the tissue shorten 3–6 %. The twitch amplitude then changes by **+11 to +119 %**. The shape changes by 4–12 % of peak even with each trace normalised.
- The sign is the surprise. On posts, the mouse model makes **more** force, because shortening opens the registration-availability gate (A_reg 0.21 → 0.39). The gate is the brake that holds the isometric twitch at 4 % of maximum.
- With the gate off, the posts cost 25–40 % of force, which is the textbook direction.
- A2Reattaching's hard `vel > 0` switch stalls ode15s once velocity is a state, so it is off in these runs. It is inactive in the isometric twitch.

### 5.3 Refit of the EHT twitch with the posts fixed (`t1_isoT_post{4,6,8}`, posts_report §3)

This uses the free set of the isometric fit plus a free σ. For L = 4 / 6 / 8 mm, the refit reaches rms **3.6 / 2.2 / 1.1 %**, against 0.77 % for the isometric fit. The 8 mm fit was stopped at iteration 39 of 40.

- The net cross-bridge factor rises 19–38 %. The isometric fit inferred the cycle 1.2–1.4× too slow.
- The thin filament moves ±30 %.
- At L ≤ 6 mm a fixed residual remains: an early peak, a sag, and an abrupt drop on re-lengthening. The beat offset drifts from 2 to 21–31 ms to hide it. This is the model's shortening response, and it is wrong for this tissue.
- At 8 mm the fit nearly recovers.
- The tissue length L decides it. **L = 5.5 mm:** Plate 6 is a Mantarray Mini plate (barcode experiment ID 409 = Mini Skeletal Muscle 12x in Pulse3D; post spacing O from the datasheet).
  - The 6 mm case applies.
  - The posts are a real test of the model's shortening response.

## 6. Limits

- The rig temperature of the rodent data is still unknown. The Q10 split in §1.5 assumes 22 °C.
- `g4_valid` is anchored on one human k_tr number (Milani-Nejad 2015 intact, 18 s⁻¹; Lewalle 2025 skinned 15).
  ±20 % on that moves the detachment factor proportionally (it is the identified direction).
- Land's XB-bound feedback on tropomyosin uses our attached fraction (0.30 at Tmax) in place of Land's XW+XS
  (0.625). This is a structural difference. It moves nothing visible in the force–Ca curve, but it would
  matter for sub-maximal dynamics in a closed loop.
- FV values in the `_fit.mat` read-outs were computed before `land_beta1` was wired. At max Ca the shift is
  negligible (Ca ≫ ca50), and the isometric protocols are unaffected (SL = `land_SLref`).
- Pi, ADP and lattice spacing of the intact cell are not in the model (literature_extension §5).
- `g4_twonly` (twitch + force–Ca only, no k_tr) did not finish. The uniform sweep shows its answer would be
  ~×0.2 with k_tr ≈ 11 s⁻¹, below the human data.

## 7. Next steps

1. Get the tissue length between the posts (the stiffness is 1.92 N/m, §5.1) and refit the `HumanTwitch` tiers
   with `c_post` fixed (σ–c_post self-consistent). Then compare the identified core speed with `g4_valid`.
2. Score ATP use against human tension cost at 37 °C to pin the hydrolysis group (the unidentified direction).
3. Add an explicit temperature block (Q10 on all rates, anchored on human k_tr 6.6/14.1/18.1 s⁻¹ at 27/32/37 °C)
   instead of folding temperature into the isoform factors. That would let one human core serve both 15 °C
   skinned and 37 °C intact data.
