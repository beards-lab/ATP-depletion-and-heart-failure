# Land-in-T-World as a human reference: literature extension

2026-10-22. Extends [`../HumanizeXB/literature_log.md`](../HumanizeXB/literature_log.md) and does not repeat it.
That log covers human vs rodent k_tr, V0, ATPase, solution kinetics, SRX and metabolites. The question
here is narrower: **what is the Land 2017 contraction model inside T-World actually calibrated on, and
which of its outputs can serve as human targets for our rodent-fitted XB model?**

Verification key (same as the log): **V** = I read it in the paper's own full text, tables or
supplement; **R** = taken from a review or citing paper; **U** = abstract or snippet only. **D** = derived
in this note from the published equations or parameters (scripts:
`scratchpad/scripts/land_rates.py` and `land_fv.py`; they are not in the repo, and the numbers are given
below so they can be re-derived).

Primary sources read in full:

- **Land 2017**: Land S, Park-Holohan S-J, Smith NP, dos Remedios CG, Kentish JC, Niederer SA. *A model
  of cardiac contraction based on novel measurements of tension development in human cardiomyocytes.*
  J Mol Cell Cardiol 2017;106:68–83. doi:10.1016/j.yjmcc.2017.03.008. Read as the green author-accepted
  manuscript (KCL Pure).
- **Margara 2021**: Margara F, Wang ZJ, Levrero-Florencio F, Santiago A, Vázquez M, Bueno-Orovio A,
  Rodriguez B. *In-silico human electro-mechanical ventricular modelling and simulation for drug-induced
  pro-arrhythmia and inotropic risk assessment.* Prog Biophys Mol Biol 2021;159:58–74. PMC7848595.
  Main text and supplement mmc1 (Table S1, S2, S5, S6).
- **Tomek 2026 (T-World)**: Tomek J et al. *T-World Virtual Human Cardiomyocyte. I. Development,
  Validation, and Cell Arrhythmogenesis.* Circ Res 2026;138:e328073. doi:10.1161/CIRCRESAHA.125.328073.
  Main text from the Szeged repository copy. Supplement read from the bioRxiv v1 preprint
  (10.1101/2025.03.24.645031, media-1.pdf, section "Contraction modelling"). The published supplement
  may differ from the preprint one.
- **Prodanovic 2022**: Prodanovic M, Geeves MA, Poggesi C, Regnier M, Mijailovich SM. *Effect of myosin
  isoforms on cardiac muscle twitch of mice, rats and humans.* Int J Mol Sci 2022;23:1135. PMC8835009.
- **Mijailovich 2021**: Mijailovich SM, Prodanovic M, Poggesi C, et al. *Multiscale modeling of twitch
  contractions in cardiac trabeculae.* J Gen Physiol 2021;153:e202012604. PMC7852458.
- **Patel 2023**: Patel JR, Park KJV, Bradshaw AS, Phan T, Fitzsimons DP. *Cooperative mechanisms
  underlie differences in myocardial contractile dynamics between large and small mammals.* J Gen
  Physiol 2023;155:e202213315. PMC10509357.
- **Stehle 2024**: Stehle R. *Phosphate rebinding induces force reversal via slow backward cycling of
  cross-bridges.* Front Physiol 2024;15:1476876. PMC11747208.

---

## 1. Land 2017: what was measured and how "intact" was made

### 1.1 Preparation and conditions (V)

| item | value |
|---|---|
| tissue | frozen LV myocardium from **healthy unused donor hearts, Sydney Heart Bank**; the number of donors is **not stated** |
| preparation | **skinned single myocytes / myocyte fragments** (glass homogenisation, 0.5 % Triton 30 min). Ends glued (silicone or UV glue) to an Aurora 403A force transducer and 315C motor |
| **temperature** | **37 °C** (protocols "as Hoskins 2010, except at 37 °C rather than 15 °C") |
| solution | MgATP 5, free Mg²⁺ 1, **Pi 1.2 mM**, PCr 10, EGTA 10, BES 100, K-propionate 55, DTT 2. pH 7.1 at 37 °C, **ionic strength 0.20 M**. **No dextran**: 3 % dextran T500 was tried and stopped perfusion |
| SL | rest 1.95–2.05 µm. Force–pCa at SL 1.8, 2.0, 2.2 µm. Velocity protocols start at SL 2.3 µm |
| rundown | corrected with a reference pCa (5.96 or 5.81). Experiment stopped at > 20 % decline (about 30 activations) |
| n | passive: 7 cells. Force–pCa: **5 cells**. Quick stretch: n = 5 (0.5 %, 2 %), n = 11 (1 %) traces. Ramp shortening: 7–11 % CL in 100–300 ms (0.54–2.53 µm/s) |

### 1.2 Measured and fitted skinned values (V unless marked)

| quantity | value | note |
|---|---|---|
| T_ref (max active tension at resting length) | **40.5 ± 14.9 kPa** | fitted per cell, mean ± SD |
| [Ca]T50 (troponin midpoint parameter) | **2.5 ± 0.66 µM** | the text gives the cells' "calcium sensitivity" as ~3 µM (pCa50 ≈ 5.5) |
| n_Tm (TM cooperativity) / n_TRPN | 2.2 / 2 (fixed, from mouse) | text: "relatively low Hill coefficient" in skinned cells. Composite force n_H ≈ 3.2 from the fitted equations (D) |
| length dependence | β0 = 2.3 (max-force gain), β1 = −2.4 (Ca50 shift) | no change in cooperativity across SL 1.8–2.2 |
| k_tr | **not measured**. A 10 % release and re-stretch at 40 ms was used only to stabilise sarcomeres, and "force recovery … was complete" after 1–2 s | so human skinned 37 °C recovery is ~1 s scale (U-level inference) |
| quick stretch 0.5 / 1 / 2 % in 10 ms | instant rise, a dip below the new steady state, then recovery over **several hundred ms**. Shortening steps give a monotonic recovery | the 10 ms stretch is slower than the 2 ms used at 15 °C. Glue compliance is suspected (an SL overshoot was seen) |
| ramp shortening, 10 % in 100 / 200 / 300 ms | fraction of active force at ramp end **≈ 0.2 / 0.4 / 0.5** (the centres used in the cost function) | skinned model reproduces 0.11 / 0.29 / 0.43 (D) |
| passive viscous component | 44 ± 5 % of passive force, 75 % of it decays within 92 ± 24 ms. Passive tension 3.2 ± 1.45 kPa at the largest step | |
| derived skinned cycle | k_uw 26, k_wu 22, k_ws 4, k_su 6 s⁻¹. Duty ratio r_s 0.25 and r_w 0.5 **fixed, not fitted** | the text states a cycling rate of "6/s, ≈ 2× an ATPase estimate of 3/s". That estimate is Narolska 20 °C ATPase × Q10 3.5 |

### 1.3 How the intact parameters were obtained (V)

1. **No intact human force–Ca, k_tr, step or velocity data exist in the paper.** The intact model is
   the skinned model plus changes. It was fitted to **isometric twitch time courses** collected from the
   literature and driven by **one human Ca transient** from Coppini et al. 2013 (*Circulation*
   127:575; surgical septal myocytes, peak < 1 µM, with peak Ca around 0.6 µM).
2. Twitch targets: **TTP 147–172 ms, RT50 109–125 ms, RT95 291–377 ms**, from LV muscle strips at body
   temperature: Mulieri 1992 (*Circulation* 85:1743) and Pieske 1996 (*JCI* 98:764). The cost function
   requires peak ≥ 50 kPa and penalises minimum tension.
3. The fit varied [Ca]T50, n_Tm and k_u alone and failed (cost 462). Factors **μ (k_ws) and ν (k_uw),
   each in [1, 12]**, were then added.
   - **μ = 3** from twitch kinetics (k_ws 0.012 ms⁻¹, "≈ 1/8 of the rate-limiting rate in the mouse
     model").
   - n_Tm = 5, [Ca]T50 = 0.805 µM, k_u = 1 ms⁻¹ (upper bound of the sweep).
   - **ν was unconstrained by the twitch** (4–12 all equivalent). **ν = 7 was chosen from biventricular
     FE simulations**, as the knee of the ejection-fraction-vs-ν curve on three patient meshes (k_uw > 0.18).
4. **T_ref = 120 kPa was set, not fitted**: "not constrained by this data … consistent with force
   required for whole organ contraction" (Land 2012 mouse and Campbell 2016).
5. Result at 1 Hz: TTP 175, RT50 121, RT95 281 ms, peak 51 kPa. The skinned model gave 237 / 190 /
   447 ms and 34.8 kPa.
6. Land's own reading: the gap between skinned and intact is *probably preparation* (lattice swelling,
   end compliance of the glue, freeze/thaw damage), not physiology. They note that rodent skinned XB rates
   *do* work in organ models (Tewari 2016).
7. **Intact-mode FV and step responses are not validated against any data.** The only check is that
   the skinned ramp data are "well outside" the force needed for ejection, which was assumed to be
   ~70 % force at 20 % shortening in 150–200 ms (from the organ model, not from a measurement).

**Verdict (Q1).** Land's skinned 37 °C human dataset is real but small (5 cells), noisy and probably
compliance-slowed. **Land "intact" is an extrapolation.** Its Ca sensitivity and cooperativity are tuned to
one Ca transient and literature twitches. The cross-bridge rates come from μ (twitch timing) and ν
(ejection fraction). T_ref is an assumption. Note also that μ scales k_ws, k_su and the S-distortion
decay together, and ν scales k_uw, k_wu and the W-distortion decay together (Eqs 23–28). So every
"intact" velocity response is the skinned one with its time axis compressed by 3 to 7, not something
measured.

---

## 2. What T-World and ToR-ORd-Land changed, and why

### 2.1 Parameter lineage (V)

| parameter | Land 2017 skinned | Land 2017 intact | Margara 2021 ToR-ORd+Land | **T-World** | T-World stated basis |
|---|---|---|---|---|---|
| k_TRPN (koff) | 0.1 ms⁻¹ | 0.1 | 0.1 | **0.07854** | none given |
| n_TRPN | 2 | 2 | 2 | **1.65** | Davis 2007 *Biophys J* 92:3195 (TnC Ca binding in situ) |
| [Ca]T50 | 2.5 µM | 0.805 | 0.805 | **0.7645** (× TnI-PKA factor) | none given |
| k_u (ktm_unblock) | 1 ms⁻¹ | 1 | **0.021** | **0.02626** | none given |
| n_Tm (nperm) | 2.2 | 5 | **2.036** | 2.036 | from Margara |
| TRPN50 (perm50) | 0.35 | 0.35 | 0.35 | 0.35 | |
| ν (k_uw scale) | 1 | 7 | 7 | **10.16** | none given |
| μ (k_ws scale) | 1 | 3 | 3 | **3.94** | none given |
| T_ref | 40.5 kPa | 120 | 120 | **80** | none given. The code comment says only "Jakub updated" |
| PKA | – | – | – | Ca50 × (1.45 − 0.45…) via TnI. k_ws and the uw flux × (1 + f_MyBPC/2). T_ref × (1 + 0.26 f_MyBPC) | Negroni-style split. The T_ref gain is from Herron 2001 (rat skinned) |

- **Margara 2021** (V, supplement S2).
  - Calibration used **only n_Tm and k_u**, by genetic algorithm, against twitch peak 15–25 kPa,
    TTP 147–172, RT50 109–125 and RT95 291–377 ms. **k_uw and k_ws were screened at ±10 % and "did not
    exert a significant effect on active tension"**, so they were never calibrated.
  - Calibration data: **Pieske 1996** (LV trabeculae, non-failing, 1 Hz, 37 °C): 13.7 ± 1.8 mN/mm²,
    TTP 165 ± 7, RT50 116 ± 6, RT95 334 ± 43 ms. **Mulieri 1992** (LV strips from CABG patients,
    1.2 Hz, 37 °C): 22.8 ± 1.4, TTP 157 ± 10, RT50 117 ± 8, "RT95" 477 ± 31 ms (time to complete
    relaxation). **Rossman 2004** (RV donor trabeculae, 37 °C): TTP 235 ± 13 / 151 ± 6, RT50 153 / 98,
    RT95 309 / 173 ms at 0.5 / 2–2.5 Hz.
  - Validation was qualitative only: force–frequency vs Mulieri 1992. Length dependence vs Vahl 1997
    (×5.5 force from 0.8 to 1.0 L_max; TTP 175 ± 23, peak-to-90 % relaxation 240 ± 25 ms) and Holubarsch
    1998 (+36 % force from 90 to 100 % L_opt).
  - Effect on the steady-state force–Ca curve (V, S5): **Ca50 0.60 → 0.55 µM, T_max 119.1 → 106.8 kPa,
    n_H 6.2 → 2.9**. My closed-form steady state reproduces this (0.595 / 119 / 6.4 → 0.556 / 106.8 /
    3.07, D), which confirms the formula used below.
- **T-World** (V, bioRxiv supplement "Contraction modelling").
  - Land was chosen over Negroni because twitch force reaches **~28 % of maximal force**, consistent
    with "25–70 %" (Yue 1987, Marban 1987: ferret). Negroni-in-Morotti2021 reaches ~4 %.
  - The changes above are listed **without a fitting procedure or targets for the contraction part**.
  - The main-text Fig 1D shows tension vs the Margara ranges (TTP, peak, RT95). Population-of-models
    criteria (supplement Table IS): peak 5–40 kPa, TTP 120–200 ms, peak-to-95 % 200–600 ms.
  - Force–frequency validated: developed force rises **to 170 %** and then falls at high rates
    (Fig 2J–K, vs human trabeculae data incl. Mulieri 1992 and Pieske 1995/1999). β-adrenergic
    stimulation: contractility × 2.63. **No k_tr, step, length-perturbation or FV validation.**
- **Why T_ref = 80**: not documented in the paper, supplement or code. **Inference (D, unverified):**
  T-World's own steady-state T_max at saturating Ca is **71 kPa** (n_H 2.5, Ca50 0.49 µM). With a twitch
  of ~28 % of maximum that gives a twitch of ~20 kPa, the middle of Margara's 15–25 kPa target. T_ref 120
  would put the twitch near 30 kPa, above that window. So T_ref looks like a pure amplitude scale to the
  twitch target and carries no kinetic information.
- **Ca transient validation** (V): T-World vs Coppini 2013 (CaT TTP 47.8 ± 10, RT50 151 ± 89, RT90 316 ± 161
  ms; Margara Table 1) on TTP, CaTD90 and amplitude. Margara notes the disagreement with Piacentino 2003
  and Høydal 2018 on TTP. ToR-ORd (Tomek 2019 *eLife* 8:e48890) is unchanged at the Land level; it
  uses steady-state TnC buffering and has no Land.

### 2.2 What the T-World Land parameters imply (D)

At saturating Ca, B = 0, with no distortion terms. "XB eigenvalue (slow)" is the slow eigenvalue of the
U–W–S system. It is the Land model's k_tr: Land has no feedback from cross-bridges to tropomyosin, so
redevelopment after a release is set by the cross-bridge cycle alone.

| set | k_uw / k_wu / k_ws / k_su (s⁻¹) | **slow eigenvalue ≈ k_tr** | fast | ATP per site at T_max (k_su·r_s) | TM unblock / block (s⁻¹) | SS T_max / Ca50 / n_H | V_max (L/s, steady ramp) |
|---|---|---|---|---|---|---|---|
| Land skinned | 26 / 22 / 4 / 6 | **8.4** | 50 | 1.5 | 1000 / 265 | 36.6 / 1.75 / 3.2 | **≈ 1.0** |
| Land intact | 182 / 170 / 12 / 18 | **24.4** | 358 | 4.5 | 1000 / 14 | 119 / 0.60 / 6.4 | **≈ 3.5** |
| Margara | same as intact | 24.4 | 358 | 4.5 | 21 / 6.6 | 107 / 0.56 / 3.1 | ≈ 3.5 |
| **T-World** | **264 / 248 / 15.8 / 23.6** | **32.0** | 520 | 5.9 | 26 / 8.3 | **71 / 0.49 / 2.5** | **≈ 4.8** |

Steady force–velocity (D, constant-velocity shortening to steady state, saturating Ca, L_fac = 1),
as F/F0:

| v (L/s) | 0.25 | 0.5 | 1 | 2 | 3 | 4 | 5 |
|---|---|---|---|---|---|---|---|
| Land skinned | 0.54 | 0.28 | 0.00 | −0.20 | | | |
| Land intact | 0.92 | 0.84 | 0.69 | 0.40 | 0.13 | −0.13 | |
| **T-World** | 0.94 | 0.89 | 0.77 | 0.55 | 0.34 | 0.13 | −0.07 |

- **The Land FV is almost linear and runs to negative force** beyond V_max. There is no hyperbolic
  curvature: a/P0 is effectively > 1, while real cardiac a/P0 is 0.05–0.4 (log §3). This is the
  distortion-decay structure, not a calibrated FV.
- **T-World never exercises it.** `lambda = 1` and `lambda_rate = 0` are hard-coded, so T-World Land is
  isometric only. The ν = 10.16 and μ = 3.94 changes act only on twitch timing.
- Human anchors for the 32 s⁻¹ k_tr equivalent at 37 °C (log §2): intact K⁺-contracture k_tr is
  **18 s⁻¹** (Milani-Nejad 2015), and skinned human fibres are 15 ± 3 s⁻¹ (Lewalle 2025). **T-World Land is
  about 1.8× faster than intact human k_tr and about 2× faster than skinned at 37 °C.** Land intact (24) is
  ×1.35 faster. Land skinned (8.4) is ×0.5–0.6 of both, which fits Land's own suspicion that their cells
  were compliance-slowed.
- ATP per site in T-World (5.9 s⁻¹ at T_max) vs a human estimate at 37 °C: tension cost 0.5 s⁻¹ per head
  at 20 °C × Q10 3.5^1.7 ≈ 4 s⁻¹. Same order, ×1.5.

---

## 3. Human data at 37 °C and at known temperatures, not in the log

| measurement | value | prep, T | source | ver. |
|---|---|---|---|---|
| skinned human myocyte, 37 °C: T_ref, Ca50, β0/β1, ramp and stretch transients | §1.2 | skinned LV myocytes, 37 °C | Land 2017 | V |
| twitch, LV trabeculae, non-failing | 13.7 ± 1.8 mN/mm², TTP 165 ± 7, RT50 116 ± 6, RT95 334 ± 43 ms | 1 Hz, 37 °C | Pieske 1996 *JCI* 98:764, via Margara Table 1 | R |
| twitch, LV strips (CABG patients, *not* donors) | 22.8 ± 1.4, TTP 157 ± 10, RT50 117 ± 8, complete relaxation 477 ± 31 ms | 1.2 Hz, 37 °C | Mulieri 1992 *Circulation* 85:1743, via Margara | R |
| twitch, RV donor trabeculae | TTP 235 / 151, RT50 153 / 98, RT95 309 / 173 ms | 0.5 / 2–2.5 Hz, 37 °C | Rossman 2004, via Margara | R |
| length dependence, donor LV | ×5.5 force from 0.8 to 1.0 L_max; TTP 175 ± 23, peak-to-90 % 240 ± 25 ms | 1 Hz, 37 °C | Vahl 1997, via Margara S6 | R |
| length dependence | +36 % force from 90 to 100 % L_opt | 0.5 Hz, 37 °C | Holubarsch 1998, via Margara S6 | R |
| **same-lab skinned k_tr, max Ca, 22 °C** | **mouse LV 29.8 ± 2.1; pig LV (β) 2.9 ± 0.2; pig LA 14.5 s⁻¹**. P0 21.5 / 17.9 / 22.6 mN/mm². n_H 4.0 / 4.6 / 3.2. pCa50 5.78 / 5.70 / 5.69 | skinned multicellular, SL 2.2, **22 °C**, 4 mM MgATP | Patel 2023, Table 1 | V |
| pig vs mouse k_tr–pCa | pig LV k_tr is near-maximal at low Ca (flat k_tr–pCa). Mouse k_tr is steep (3.9 at pCa 6.0 → 29.8 at pCa 4.5) | same | Patel 2023 | V |
| intact vs skinned XB kinetics (sinusoidal analysis, processes B/C/D) | "nearly identical" apparent rate constants; "not altered by the skinning procedure" | ferret RV, Ba contracture vs Ca-activated skinned, 20 °C, 1 mM Pi, 200 mM IS | Saeki, Kawai & Zhao 1991 *Circ Res* 68:772 | U |

- **Patel 2023 is the closest-to-our-rig β/α number in the literature**: skinned multicellular,
  same lab, 22 °C (about the assumed Baker rig temperature). The **β-ventricle/α-ventricle k_tr ratio is
  0.097**. That matches the 0.10–0.12 the log gets at 15 °C (Vitale, Edes), so the ratio is roughly
  temperature-independent from 15 to 22 °C. Pig β is a human surrogate (Pereira 2001: pig β is about
  0.8 of human in k_tr).
- **Human Q10 of XB kinetics**: no new human temperature series found. The only human series remains
  Milani-Nejad 2015 intact, 27–37 °C, Q10 ≈ 2.8 (in the log). MUSICO (Prodanovic 2022) ran human
  twitches at 25 °C using Chung/Janssen data. Its table title says "25 °C"; I could not verify the
  temperature of the underlying experiments.
- Not found: any human **intact** FV or isotonic V_max at 37 °C, or any human skinned k_tr at both 25
  and 37 °C.

---

## 4. Human-vs-rodent parameter sets in published XB models

### 4.1 MUSICO (Prodanovic 2022, Table 2; 25 °C, intact trabeculae twitches of Chung et al.) (V)

| step | mouse α | rat α | human β | human α | **human β / mouse α** | human β / rat α |
|---|---|---|---|---|---|---|
| k+A (myosin–actin binding) | 330 | 160 | 60 | 60 | **0.18** | 0.38 |
| k−A (weak detachment) | 55 | 40 | 40 | 40 | 0.73 | 1.0 |
| ΔG_stroke (k_BT) | −13 | −13 | −11.3 | −12.5 | (β/α −11.3 in every species) | |
| k−Pi cap (reverse stroke) | 40 | 33 | 10 | 30 | 0.25 | 0.30 |
| **k+D (ADP release)** | 150 | 120 | **10** | 22 | **0.067** | 0.083 |
| k+H / k−H (hydrolysis) | 150 / 15 | 150 / 15 | 30 / 5 | 150 / 15 | 0.2 / 0.33 | 0.2 / 0.33 |
| model output: T_max at 10 µM Ca (kPa) | 133 | 116 | 114.5 | 125 | 0.86 | |
| model output: ATPase at max Ca (s⁻¹) | 2.25 | 1.56 (100 % α) | **0.23** | 0.43 | **0.10** | 0.15 |
| model output: n_H / pCa50 | 4.9 / 6.18 | 5.0 / 6.15 | 4.8 / 6.15 | 4.9 / 6.14 | ~1 | |

- Shared parameters are identical across species (Ca binding, regulation, parked state). Only these
  seven XB parameters change. The **β/α factor alone within humans is ×0.45 (k+D) and ×0.2 (k+H)**. The
  remainder is a "species size" factor applied to k+A and the stroke cap.
- Rat MUSICO at 27.5 °C (Mijailovich 2021, Table 1, V): k+A 226, k−A 46, k+D 60, k+H 100, k−H 10 s⁻¹.
  The same model family at a different temperature gives different rat numbers, so treat these as
  fitted values, not measurements.

### 4.2 Land family (V via Land 2017 text; Land 2012 not obtained)

| | mouse (Land 2012 *J Physiol* 590:4553) | human intact (Land 2017) | ratio |
|---|---|---|---|
| rate-limiting XB rate | k_xb ≈ 0.1 ms⁻¹ (implied by "k_ws 0.012 ≈ 1/8 of mouse") | k_ws 0.012 ms⁻¹ | **≈ 0.12** |
| T_ref | 120 kPa (Land 2017 says it was carried over) | 120 → 80 in T-World | – |
| n_TRPN, k_TRPN, TRPN50 | 2, 0.1 ms⁻¹, 0.35 | inherited unchanged ("TnC highly conserved") | 1 |

Land 2012 full text was not available (Europe PMC returned no text). Its parameter table is unverified
here.

### 4.3 Other model families

- **Mijailovich/Geeves** (log §6): k+A 330 (mouse) vs 60 (human), fitted. Already logged; consistent
  with 4.1.
- **Niederer 2006 (rat, 22 °C) vs human**; **Rice 2008 Q10 table** (rat, 22 → 37 °C; to my memory
  Q_fapp 6.25, Q_gapp 2.5, Q_gxb 6.25): **not verified in this pass (U)**. If Rice-style Q10s are ever
  used, read Rice JJ et al. *Biophys J* 2008;95:2368, Table 1, first.
- **Campbell MyoSim/FiberSim human fits**: none found with tabulated human rates (one search). The
  Kentucky human-myocardium work exists but no parameter table was located.

**Cross-model consensus on the human/rodent-α ratio** (all values are model fits to data):
ATPase ×0.1 (MUSICO) to ×0.25 (tension cost, measured). Rate-limiting detachment or ADP release
×0.07–0.12 (MUSICO, Land). Attachment ×0.18 (MUSICO). k_tr ×0.10 (measured, Patel 2023 and the log).
Force ×0.86–1.

---

## 5. Intact 37 °C vs skinned rodent: factors that are not species

| factor | Land intact / T-World | our model (Baker skinned) | quantitative effect | ver. |
|---|---|---|---|---|
| **temperature** | 37 °C (twitch targets) | unrecorded, assumed 20–25 °C | k_tr Q10 2.2–3.5 (rodent), 2.8 (human intact 27–37). 37 vs 22 °C → **×4–7 on rates**, ×1.3 on T_max (log) | V (log) |
| **Pi** | Land skinned solution had **1.2 mM Pi**; intact cytosol ~1–1.4 mM | **0 Pi** | Guinea-pig myofibrils, 10 °C: force falls **−0.08 per decade [Pi] at ≤ 1 mM** (−0.51 per decade at ≥ 2.5 mM). Hyperbolic Pi50 8.4 mM. **k_tr rises 0.143 s⁻¹ per mM on 1.81 (+8 %/mM)**, so 0 → 1 mM ≈ −5 to −8 % force, +8 % k_tr. Per +10 mM Pi: **human myocytes k_tr ×1.5–2.4, force ÷2.5**; mouse k_tr ×2.9; rat ×3.8 (force ÷3); pig ×1.6. **Pi sensitivity is larger in α-MHC** | V (Stehle 2024 + its citations of Edes 2007, Papp 2014, Hinken & McDonald 2004 = R) |
| ADP | intact cytosolic 45–90 µM (log §8.2) | 0 | Human and rat skinned myocytes: physiological ADP **raises force at any Ca and causes Ca-independent force** (diastolic stiffness); 76 % of diastolic stress from XBs at pathological ADP + Ca, 37 °C, rat. Numbers at max Ca not obtained | U (Sequeira 2015 *J Physiol* 593:3899, abstract) |
| **lattice spacing** | intact (constant-volume lattice) | skinned (swollen, no dextran) | Intact lattice spacing is **smaller than skinned at every SL** (rat; Irving 2000 *AJP* 279, snippet). It stays constant from diastole to systole (Farman 2007 *Biophys J*, V abstract). 1 % dextran matches short-SL spacing to long-SL spacing but does **not** change Ca sensitivity (Konhilas 2002 *Circ Res*, U). Bovine: 5 % dextran raises force and Ca sensitivity, 15 % lowers both (U). k_tr at matched submaximal force is **faster at short SL / wider lattice** (Adhikari 2004 *Biophys J*, rat, V abstract). **No cardiac study measuring k_tr at maximal Ca under dextran was found** | U/V |
| skinning per se | – | – | Ferret, 20 °C, 1 mM Pi: XB rate constants **unchanged by skinning** (Kawai 1991). Land 2017 attributes their 3–7× gap to preparation (lattice, glue compliance, freezing), **not** to an intact/skinned law. Rodent skinned rates work in organ models (Tewari 2016) | U / V |
| ionic strength | ~0.18–0.2 M | Baker solution unknown here | Land solution 0.20 M. Solution kcat falls 60 % from 20 to 50 mM KCl (log) — matters only for solution-to-fibre translation | V |
| MgATP | ~5–8 mM | 8 mM | flat above ~2 mM at max Ca for force; k_tr is ATP-dependent below that (log) | – |
| PKA / phosphorylation | T-World baseline f_PKA ≈ 0; ARS × 1.5 on k_ws and k_uw flux | donor/rodent state unknown | MyBP-C-PKA raises k_tr only at submaximal Ca (Chen 2010 *JGP*, mouse, V abstract) | V |

---

## 6. Implications for fitting our XB model to Land-in-T-World

**What Land-in-T-World is validated on.** It is checked only against **isometric 37 °C twitch time
courses**: TTP, RT50, RT95 and amplitude, at 1–1.2 Hz, from LV strips and trabeculae (Pieske 1996,
Mulieri 1992 from CABG patients, Rossman 2004). Beyond that come a qualitative force–frequency check,
qualitative length dependence (Vahl 1997, Holubarsch 1998), a "twitch ≈ 28 % of T_max" heuristic, and
one Ca transient source (Coppini 2013). That is all of it. Its cross-bridge rates were set by μ (twitch
timing) and ν (ejection fraction in a 3-mesh FE model). T-World then moved them again (ν 7 → 10.16,
μ 3 → 3.94, k_u, koff, Ca50, n_TRPN, T_ref 120 → 80) without published targets. Margara found k_uw and
k_ws to have no significant effect on the twitch. So the twitch barely constrains the two parameters
we would most want to transfer.

**Trustworthy targets** (a human 37 °C model should match them; they are anchored in data):

1. **Isometric twitch shape at 37 °C, 1 Hz, driven by T-World's Ca**: TTP ~150–175 ms, RT50 ~110–125 ms,
   RT95 ~290–380 ms. Treat these as **joint Ca-handling + thin-filament + XB** targets. They mostly
   identify Ca50, cooperativity and thin-filament kinetics, not the cycle rates.
2. **Twitch amplitude relative to T_max** (~25–30 %) and the **shape of the force–frequency curve**
   (positive to ~170 %, then falling). Only the ratios matter. T_ref is a free scale (120 vs 80 is
   undocumented), so **do not fit absolute kPa to Land**; normalise.
3. **Steady-state force–Ca of T-World Land** (Ca50 0.49 µM, n_H 2.5, D) as the intact Ca-sensitivity
   target. Calibrated, but indirectly: no intact human force–Ca measurement exists.

**Extrapolations (do not use as targets, or weight them as priors only):**

4. **k_tr-equivalent (32 s⁻¹ in T-World, 24 in Land intact).** No k_tr data underlie it. It is 1.8×
   above measured human intact k_tr at 37 °C (18 s⁻¹). Use the measured 15–18 s⁻¹ instead.
5. **Force–velocity, V_max (≈ 4.8 L/s), quick-stretch and step responses.** The FV is near-linear with
   negative force beyond V_max. It is the skinned 37 °C distortion-decay structure with time compressed
   ×3–7, set by ejection fraction. T-World never runs it (λ fixed at 1). Our model's FV and
   slack/re-stretch features must **not** be fitted to Land.
6. **ATP turnover** (5.9 s⁻¹ per site): an emergent result of the fixed duty ratio r_s = 0.25. Order of
   magnitude only.

**Is "tune only the species-different parameters" sound?** Partly.

- The species/isoform factors are fairly consistent across sources: rate-limiting detachment and
  ADP release ×0.07–0.12, attachment ×~0.2, ATPase ×0.1–0.25, k_tr ×0.1 (Patel 2023, 22 °C, same lab),
  force ×~1. They can be applied as a *prior*.
- But the step from our skinned, ~22 °C, 0 Pi, swollen-lattice rodent model to Land-in-T-World also
  carries **temperature** (×4–7 on rates, the largest single factor), **Pi** (≈ −5 % force, +8 % k_tr at
  1 mM; smaller in β-MHC), **ADP** (force-raising; human β is more ADP-sensitive), and **lattice/
  preparation** effects (Kawai: none; Land: ×3–7, probably artefact).
- Land's own skinned→intact step (μ 3, ν 7) is a *fit*, not a physiological law. Applying it to our
  model would double-count, because the temperature difference is already folded into "intact".
- Recommended structure:
  1. Species/isoform scaling with priors from the measured ratios.
  2. One explicit temperature factor (Q10 ~2.8–3.5, anchored on human intact k_tr 18 s⁻¹ at 37 °C).
  3. A 1 mM Pi term.
  4. The thin-filament/Ca layer fitted to T-World's twitch and force–Ca.
  5. Score only the twitch-level targets (1–3) against Land.

**What I could not verify.**

- Land 2012 mouse parameter table.
- Number of donors in Land 2017.
- Why T-World chose koff 0.07854, ν 10.16, μ 3.94, k_u 0.02626 and T_ref 80. No fitting description
  exists in the preprint supplement; the published Circ Res supplement may differ.
- Coppini 2013 recording temperature.
- Temperature of the Chung data behind MUSICO.
- Irving 2000 and Konhilas 2002 numbers (snippets only).
- Sequeira 2015 ADP values at max Ca.
- Rice 2008 Q10 values.
- Any human intact FV.
- Any cardiac k_tr-under-dextran measurement.
