# Twitch on compliant posts: how big is the effect? (preliminary)

2026-10-26. Branch `claude/humanize-xb-model-231445`. Scripts: `MousePostsRice.m`, `postAblation.m`,
`PostsEHT.m` (this folder); refit tiers `t1_isoT_post{4,6,8}` in `Analyses/HumanTwitch`.

## Question

The Curi Bio Mantarray EHT twitch is recorded against posts, not against a rigid transducer. The
"Skeletal Muscle (12x)" posts have **k_post = 1.92 N/m = 1.92 µN/µm**. How much does that finite
stiffness change the twitch a model would predict, and therefore how much does it matter when we fit
the model to an EHT twitch as if it were isometric?

## The boundary condition

The model gains a compliant boundary, `params.c_post`, applied after `params.c_post_t0` (in
`dPUdT_CombinedTransitions`, the series-element branch). Commanded length minus
post deflection is solved exactly in the RHS:

    SL = SL(t0) - c_post*(F - F(t0)),   vel = (vel_cmd + c_post*F'*velHS)/(1 + c_post*F')

with F' = dF_SE/dL_SE. In EHT units:

    c_post = sigma * SL0 / (k_post * L)      [um of SL per kPa]

where σ is the force scale (µN per model kPa, i.e. the tissue cross-section × 1e-3 mm²) and L is
the tissue length between the posts.

**Measured fact, independent of any model:** the Plate 6 control twitch peaks at 429 µN (wells
359–503), so each post deflects **223 µm** at peak (187–262 µm).

**L = 5.5 mm: the recording is on a Mantarray *Mini* plate.**
- The Curi Bio technical datasheets (`data/travis/Mantarray [Mini] Plate - Technical Datasheet v240905.pdf`,
  dimension O) give the post spacing as **8.00 mm on the standard plate and 5.50 mm on the Mini**.
- The Plate 6 file (`metadata` sheet) has plate barcode `ML26063409-6` and post stiffness "Skeletal Muscle (12x)".
- Curi Bio's Pulse3D (v0.34.5, `utils._get_stiffness_info`) reads the plate type from the last three digits
  of the barcode before the dash:
  - 000–099 Cardiac
  - 100–199 Skeletal Muscle
  - 200–299 Variable
  - 300–399 Mini Cardiac
  - **400–499 Mini Skeletal Muscle**
- Here the digits are 409, so this is a Mini plate with 12x posts.

Assumptions:
- k_post = 1.92 N/m is taken to apply to the Mini posts.
- O is centre-to-centre spacing. The free tissue span between post surfaces is somewhat shorter, which
  only increases the effective compliance.

Shortening at peak is then 223 µm / 5.5 mm = **4.1 %**. The 4/6/8 mm cases below were run before L was
known. **6 mm is the closest** (3.7 %); 4 mm (5.6 %) brackets it from below.

## 1. Mouse-identified baseline + default Rice Ca transient (preliminary magnitude test)

**Setup.** This is exactly the paced twitch of `Analyses/CalciumTwitch/RunPaced1Hz.m`:
- `params/ExampleHighATP.m` (8 mM, the frozen mouse fit), SL 2.0 µm.
- `CaModel 'twoState'` (Marzban thin filament) driven by the analytic Rice 2008 transient, 1 Hz, 4 beats; the last beat is analysed.
- The isometric beat reproduces the Paced1Hz report (developed force 2.66 kPa, TTP 69.5 ms, RT50 90 ms, RT90 254 ms).

Two settings had to change. Neither is active in the isometric twitch (isometric Fdev identical to 4
digits):
- `UseA2Reattaching = 0`. Its hard `vel > 0` switch assumes an imposed length. With posts, velocity is a
  state, so ode15s stalls exactly where the tissue turns from shortening to re-lengthening: 1000 s of
  wall time, then failure at 75 ms. It acts only during lengthening.
- `SmoothRectifierEps = 0.01` (the newer snapshots' value) for the titin Maxwell rectifier.

**Two scalings,** both pinned to the measured 429 µN:
- **A "same tissue".** σ comes from the isometric twitch: a tissue that would make 429 µN on rigid
  posts is put on the real posts. This is the effect of the posts.
- **B "as measured".** σ is iterated until the twitch *with* posts reads 429 µN, as the plate reports it.

![mouse baseline, Rice Ca, isometric vs posts](results/mouse_posts_rice.png)

Columns as in `results/mouse_posts_rice.csv`:
- **ΔFdev** is the developed force with posts against the same tissue isometric, in model kPa.
- **rms vs iso** is the trace difference in % of isometric Fdev.
- **rms shape** compares the traces with each normalised to its own peak.

| model | scaling | L (mm) | shortening at peak | ΔFdev | TTP (ms) | RT50 (ms) | RT90 (ms) | rms vs iso | rms shape |
|---|---|---|---|---|---|---|---|---|---|
| **baseline** | isometric | – | 0 | – | 69.5 | 90 | 254 | – | – |
| | A | 4 | 6.2 % | **+11 %** | 79 | 116 | 292 | 11 % | 8.2 % |
| | A | 6 | 5.8 % | **+57 %** | 105 | 68 | 209 | 22 % | 7.2 % |
| | A | 8 | 4.9 % | **+77 %** | 102 | 57 | 188 | 25 % | 6.4 % |
| | B | 4 / 6 / 8 | 5.6 / 3.7 / 2.8 % | +63 / +102 / +119 % | 104 / 96 / 90 | 64 / 50 / 48 | 202 / 169 / 160 | 22–31 % | 6.7–7.4 % |
| **no registration gate** | isometric | – | 0 | – | 79 | 73 | 216 | – | – |
| | A | 4 | 3.3 % | **−40 %** | 104 | 64 | 240 | 11 % | 6.5 % |
| | A | 6 | 2.6 % | **−31 %** | 100 | 63 | 229 | 8.6 % | 4.8 % |
| | A | 8 | 2.1 % | **−25 %** | 96 | 64 | 225 | 6.9 % | 3.7 % |
| | B | 4 / 6 / 8 | 5.6 / 3.7 / 2.8 % | −61 / −44 / −34 % | 119 / 107 / 101 | 79 / 65 / 63 | 274 / 245 / 231 | 9–17 % | 5–12 % |

**What it says.**

1. **The effect is large: tens of percent, not a few.** At realistic post stiffness and any plausible L,
   the tissue shortens 3–6 %. The twitch changes by 25–120 % in amplitude, and TTP moves by 10–40 ms. The
   shape-only error (each trace normalised) is 4–12 % of peak. That is 5–15× the 0.77 % rms our best
   isometric EHT fit reaches. **An isometric model cannot be fitted to a post twitch without absorbing
   this into its parameters.**

2. **In the mouse baseline the posts increase force.** That is opposite to classical shortening
   deactivation, and opposite to what the same test gives on the human EHT core (§2). The cause is the
   registration-availability gate (`UseRegistrationAvailability`, `RegAvailShorteningOnly`).
   - In isometric conditions the gate holds attachment availability at A_reg ≈ 0.21. That brake is what
     makes the mouse twitch only 4 % of saturating force (2.85 kPa versus 19.3 kPa with the gate off).
   - Shortening (`vreg = max(0, −vel)`) opens the gate: A_reg 0.21 → 0.39 within 50 ms. So letting
     the tissue shorten *releases* force.
   - The gate was identified from steady-state force–velocity alone. In a twitch on posts it becomes
     shortening-induced activation, and that is the dominant effect.
   - Ablation, single beat, at a test compliance of 0.0025 µm/kPa (`postAblation.m`):

     | switched off | isometric peak (kPa) | with posts (kPa) |
     |---|---|---|
     | nothing | 2.85 | 5.15 (+81 %) |
     | A2Reattaching | 2.85 | 5.14 |
     | registration gate | 19.28 | 15.46 (**−20 %**) |
     | gate + A2Reattaching + dynamic passive + Maxwell titin | 19.29 | 15.44 |
     | filament overlap | 3.40 | 6.82 |

     Only the registration gate flips the sign. Without it, the posts reduce force by 25–40 % (A), the
     textbook direction.

3. **The relation to L is not monotonic in the baseline.** Stiffer effective boundaries (longer L)
   gave *more* force enhancement (+11 → +77 %). At L = 4 mm the tissue shortens 6 % and runs down the
   ascending limb, which offsets the gate's gain. The force trace shows a shoulder at ~500 µN.

4. **Timing.** On posts, TTP moves **later** in the mouse model (+10 to +35 ms), and RT50 shortens
   when the gate is on. In the human EHT core TTP moved **earlier** (§2). Even the direction of the
   timing artefact depends on the model, so it cannot be corrected with a generic rule.

**Plausibility of σ.** For the baseline, σ_A = 161 µN/kPa means a 0.16 mm² cross-section, or a 0.45 mm
diameter, which is a reasonable EHT. Without the gate, σ = 23 µN/kPa means 0.17 mm diameter. Either
way, σ only converts the model's kPa into the plate's µN. Its value depends on how strong the model's
twitch is (4 % of maximum here), so it is a consistency check, not a constraint.

## 2. Human EHT core (the fit `t1_isoT`, Analyses/HumanTwitch): posts added to the isometric fit

From `PostsEHT.m` (conclusions §5.1). σ is iterated so the model's post deflection matches the
measured force.

| L (mm) | shortening at peak | isometric force above measured | rms vs data (isometric fit 0.77 %) | TTP / RT50 / RT90 (ms; data 230 / 152 / 243) |
|---|---|---|---|---|
| 4 | 5.3 % | +26 % | 8.1 % | 200 / 153 / 247 |
| 6 | 3.8 % | +13 % | 9.6 % | 200 / 135 / 247 |
| 8 | 2.7 % | +7 % | 8.6 % | 190 / 155 / 263 |

Here the posts lower force (7–26 %) and pull TTP earlier. The mouse baseline does the reverse.

## 3. Refit with the posts fixed (`t1_isoT_post4/6/8`)

The t1_isoT free set (isoform and temperature factors, thin filament, beat offset) plus σ as a
**free** parameter. σ sets the post compliance, so it can no longer be solved in closed form. Posts fixed at
1.92 µN/µm, L = 4 / 6 / 8 mm. The start (t1_isoT + PostsEHT's σ) reproduces 9.6 % rms at L = 6 mm.

The question it answers: can the model on real posts get back to ~0.8 %? If it can, the isometric
fit simply absorbed the compliance into its parameters, and those parameters are biased by the post
artefact. If it can't, the model's response to shortening and re-lengthening during the twitch is
wrong for this tissue.

**Run status.**
- 4 mm and 6 mm converged.
- 8 mm was stopped on request at iteration 39 of 40, flat at 1.114 % for the last two iterations. Its
  values below come from that checkpoint (`t1_isoT_post8_ckpt.mat`). There is no finish diagnostic
  for it: no TTP/RT values and no figure.

| | isometric fit t1_isoT | posts, L 4 mm | **posts, L 6 mm** | posts, L 8 mm (stopped) |
|---|---|---|---|---|
| rms vs data | **0.77 %** | 8.05 → **3.61 %** | 9.58 → **2.19 %** | 8.57 → **1.11 %** |
| net isoform×temperature factor r_iso·r_T | 0.454 | 0.604 (+33 %) | 0.625 (+38 %) | 0.542 (+19 %), r_iso at its bound 0.5 |
| tf_k_on (µM⁻¹s⁻¹) / tf_k_off (s⁻¹) | 9.22 / 5.08 | 12.0 / 6.31 | 7.45 / 4.09 | 6.76 / 3.75 |
| tf_K_coop | 20 (bound) | 14.4 | 18.1 | 19.9 |
| beat offset (ms) | +1.7 | **+31.4** | **+20.9** | +9.1 |
| σ (µN/kPa) | 9.37 | 11.7 | 10.9 | 10.6 |
| TTP / RT50 / RT90 (ms; data 230 / 152 / 243) | 235 / 145 / 252 | 220 / 145 / 279 | 192 / 179 / 303 | – |
| activation (% of saturating) | 84 % | 66 % | 71 % | – |

![refit with posts, L = 6 mm](../HumanTwitch/results/t1_isoT_post6.png)

**What it says.**

1. **The refit recovers most of the misfit, but not all of it.**
   - rms falls from 8–10 % to 1.1–3.6 %. Most of the post artefact can be absorbed by the same free set.
   - None of the three gets back to 0.77 %, and the shorter the tissue (the larger the shortening), the
     worse the fit.
   - The remaining residual at 6 mm has a fixed shape, shown in the figure above:
     - The force peaks early (~190 ms).
     - It then sags, which the data never do.
     - It drops abruptly at ~380 ms, when the tissue re-lengthens.
   - That is the model's own auxotonic response. The parameters cannot remove it.
   - So with L ≤ 6 mm, the model's response to shortening is wrong for this tissue.

2. **Absorbing the posts biases the inferred parameters, and the bias depends on L.**
   - The net cross-bridge factor rises 19–38 %. The isometric fit inferred the cycle about 1.2–1.4×
     *slower* than the fit on posts does.
   - The thin filament (k_on, k_off) moves ±30 %, in a direction that depends on L. In every earlier
     fit it was the most stable result (HumanTwitch conclusions: within 20 % across all tiers).
   - Activation drops from 84 % to 66–71 % of saturating.
   - **The beat offset grows from 2 ms to 9–31 ms.** The offset was identified at ±2.4 ms and is meant
     only to synchronise the stimulus. A 20–30 ms offset is the fit sliding the whole twitch in time
     to hide the earlier peak the posts cause. This is a symptom, not a physiological finding.

3. **At the real L = 5.5 mm (Mini plate), the 6 mm row applies, interpolating slightly towards 4 mm.**
   - Expect rms ≈ 2.2–2.5 %, about 3× the isometric fit's 0.77 %.
   - The fixed post residual should remain.
   - So for this tissue the model's shortening response, not just a scale factor, is the dominant error.

   **Before L was known:** the model may need to know L to within a couple of mm. At 8 mm (2.7 % shortening) the fit nearly
   recovers (1.1 %), with a physiological offset (9 ms) and an unchanged thin filament. At 4 mm it
   cannot. If the true tissue length is ≥ 8 mm, the post correction is mostly an amplitude/scaling
   issue. If it is ≤ 6 mm, the model's shortening response becomes the dominant error. This depends on
   the r_iso bound at 8 mm: with r_iso at its upper bound, the 8 mm fit may improve further if the bound
   is widened.

## Bottom line (preliminary)

- The finite post stiffness is **not a small correction**. With 223 µm of deflection on a few-mm tissue,
  the twitch is auxotonic (≈3–6 % shortening). The model predicts a 25–120 % change in amplitude and a
  shape distortion 5–15× larger than our fit error.
- **Even the sign** of the amplitude change depends on one mechanism, the registration-availability gate,
  which was fitted to steady-state force–velocity only. For a fit on posts, that gate becomes the
  most consequential and least validated piece of the model.
- Fitting EHT twitches as isometric biases the inferred kinetics. Part of what the human fits
  attributed to thin-filament and cross-bridge speed (a softer kSE was always wanted) is the posts.
- Refitting with the posts fixed (§3) gets 1.1 % (8 mm), 2.2 % (6 mm) or 3.6 % (4 mm), against 0.77 %
  for the isometric fit.
  - The isometric fit had inferred the cross-bridge cycle 1.2–1.4× too slow.
  - At L ≤ 6 mm a fixed residual remains (early peak, sag, abrupt drop on re-lengthening), and the beat
    offset drifts to 20–30 ms to hide it.
  - Whether the posts are a nuisance or a model test therefore hinges on L.
- **L is now known: 5.5 mm** (Mantarray Mini, barcode experiment ID 409; 4.1 % shortening at peak). That
  sits next to the 6 mm case: the posts are a real model test here, not a scale nuisance.
- **Still needed:** confirmation that 1.92 N/m applies to the Mini posts, and ideally one twitch at a different
  post stiffness (a Mini Cardiac 1x plate). That would test the model's auxotonic prediction directly.
