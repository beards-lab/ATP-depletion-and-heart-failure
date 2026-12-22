# Can a relative EHT drug effect be carried onto a healthy human twitch model?

**Status:** 2026-10-22, complete. Worktree `C:\home\git\ATP-wt-eht`, branch `EHTRelativeTransfer`, built on `93d45df`
(the Ca layer, the HumanTwitch EHT fits and the `human_twitch_*` snapshots). Uncommitted.
**Plan:** [`approach.md`](approach.md). v1 was reviewed independently and revised to v2 before anything ran (§8 there).
**Reproduce:** `RunTransfer.m` (P1 contexts, P2 factorial gains, P3 dose maps, P4 numerics; ~1.5 h on 5 workers),
then `FixContexts.m`, `AnalyzeTransfer.m`, `AnalyzeActivation.m`, `AnalyzeInverse.m`.
Results: `results/a1_corner_gains.csv`, `a2_transfer.csv`, `c_activation.csv`, `b_inverse.csv`, `b3_mava.csv`,
`x2_dose.csv`, `transfer_maps.png`. Every number is measured on this model unless marked *estimate*.

## The proposal

Fit a healthy adult human twitch (adult Ca + humanised cross-bridge core). Read a drug's **relative** effect off the
EHT (TTP X → Y). Move the healthy model's metric by the same ratio Y/X. The claim was that this holds while the
response is linear.

## Short answer

1. **Linearity is not the condition that matters.** Ratio transfer needs the same mechanism to move the metric
   by the same relative amount in both tissues: the EHT→adult **transfer map must be the identity**. That can fail
   for an infinitesimally small dose, and here it fails mostly at small and moderate doses.
2. **One context factor decides it: activation level.** The EHT fits put the twitch at **84 % of saturating force**
   (80 % on the other core). An adult twitch is *estimated* at 25–60 %. In a 2⁵ factorial over Ca-transient shape,
   activation, thin-filament speed, cross-bridge core and series compliance, activation carries almost all the change
   in every Ca-side and attachment-side gain. An "adult" model with adult Ca shape, a 2× faster thin filament and a
   2× stiffer series element, **but held at the EHT's 84 % activation**, reproduces the EHT effects. Any adult at
   25–60 % activation does not (§2).
3. **What goes wrong is specific and has a sign.** At 84 % activation the EHT twitch has a near-flat top. Anything that
   lowers activation (less Ca, less attachment, desensitisation, SRX parking) there **shortens relaxation** by
   15–45 ms. The same mechanism in an adult at 40 % **lengthens or leaves relaxation unchanged**. Force effects of
   the same mechanisms are **2–10× larger** in the adult. So for most mechanisms a ratio taken from the EHT gets RT50 and
   RT90 **wrong in sign**, and force wrong by tens of percentage points (§3).
4. **What transfers safely:** 10 %→peak (rise) for most mechanisms, all of the Ca-decay (SERCA-like) effects on
   times within ~10 ms, per-head force (`kstiff`, i.e. sarcomere loss/disarray: ±5 pp), and **large** force losses
   (≥ 80 %: everything converges at zero). Pi release (`k1`) is invisible in both.
5. **Energetic mechanisms (ADP release, low ATP, SRX stabilisation) cannot be read off the EHT at all.** The equally
   good EHT fits disagree on them, even on the sign (2 mM ATP: +19 % force on one core, −24 % on another). Here the
   uncertainty sits in the EHT read-out itself. It is not a transfer problem (§4).
6. **The fix is mechanism-informed transfer, not a ratio:** fit the mechanism(s) to the **multi-metric** EHT change on
   the EHT model, then apply the same mechanism to the healthy model. With four shape metrics (force, 10 %→peak, RT50,
   RT90) the set of mechanisms still consistent with the data predicts the adult RT50 to within a median range of
   **11 ms** that always contains the truth. Ratio transfer is off by a median **17 ms** (max 44). For RT90 the
   figures are 15 ms against 43 (max 92). **With force alone (the current Prism data) the mechanism is not
   identified** and the adult prediction spans > 100 percentage points (§5).

## 1. Setup

**EHT side:** the HumanTwitch fits to the Plate 6 control twitch with the fixed hiPSC Ca transient. The four used are
`t1_isoT` (realistic core), `s3_free` (noise-floor core), `s3_free_c` (fast-cycle / slow-SRX family) and `t1_caFast`
(refit under the fast edge of the literature Ca shape). Their spread is the uncertainty of the EHT read-out.

**Adult side:** a *probe of context*, not a validated adult model. There are no adult human twitch data in the repo,
and the adult fit from the other thread was not available. It starts from `t1_isoT`'s humanised core and moves five
factors to adult levels (2⁵ = 32 contexts):

| factor | EHT level | adult level | basis |
|---|---|---|---|
| Ca shape | hiPSC (TTP ~93 ms, peak→50 % 186 ms) | adult LV (τr 18 ms, t50 210 ms: TTP ~70, peak→50 % ~150) | `HumanTwitch/literature_ca_transient.md` |
| activation (twitch / saturating developed force) | as fitted, 0.84 (`t1`) / 0.80 (`s3`) | 0.40 | *estimate*; scanned 0.25 / 0.40 / 0.60 |
| thin-filament speed | as fitted | k_on and k_off ×2 (same steady sensitivity; cTnI) | direction from Davis 2007; magnitude *estimate* |
| core | `t1_isoT` | `s3_free` | the two equally good EHT cores |
| series compliance | fitted kSE | kSE ×2 (no compliant post) | *estimate* |

Activation is re-targeted last by `k_on`, so the factors are orthogonal. The adult corner `A_t1` has 10 %→peak 122 ms,
RT50 90 ms and RT90 199 ms (EHT: 182 / 143 / 251 ms).

**Mechanisms:** ten single levers, applied identically in both contexts over dose grids that reach the readings real
drugs need. They are Ca amplitude (ICaL/SR load: diltiazem, iso), Ca decay (SERCA/PLB), attachment `ka`
(mavacamten-like), Pi release `k1`, SRX stabilisation (mavacamten IHM), ADP release `k2`, MgATP, thin-filament
`k_off` / `k_on` (de/sensitisers) and cross-bridge stiffness (per-head force).

**Metrics are offset-free.** The Mantarray stimulus is not synchronised with force, so stimulus→peak cannot be used.
The metrics are peak force, 10 %→peak, RT50, RT90 and W50, with the peak interpolated parabolically and crossings
interpolated. They are compared against the between-well SD of the 15 Plate 6 controls: force CV 11 %, 10 %→peak
3.0 ms, RT50 4.5 ms, RT90 5.9 ms, W50 6.9 ms.

**Numerics (P4):** 3 against 10 beats, and RelTol 1e-3 against 1e-5, agree to ≤ 0.03 ms and ≤ 0.02 % on the slowest
(SRX, low ATP) and weakest (`k1`) cases. 2,100 twitches in total; none failed.

## 2. Which context factor breaks transfer (factorial, `results/analyze.log` A1b)

Local log-gain S = d log(metric)/d log(dose). The table shows the main effect of moving each factor from its EHT to
its adult level, averaged over the other four factors, for RT50 and force.

| lever | RT50: Ca shape | **activation** | TF speed | core | kSE | force: **activation** | core |
|---|---|---|---|---|---|---|---|
| Ca amplitude | −0.03 | **−1.02** | −0.06 | +0.14 | +0.11 | **+2.28** | −0.09 |
| Ca decay | −0.05 | **−0.35** | +0.05 | +0.09 | +0.03 | +0.44 | −0.08 |
| ka | +0.01 | **−0.26** | −0.04 | −0.06 | +0.05 | **+0.70** | −0.03 |
| tf_k_on | −0.00 | **−1.37** | −0.14 | +0.17 | +0.16 | **+2.74** | −0.12 |
| tf_k_off | −0.03 | **+1.34** | +0.21 | −0.16 | −0.13 | **−2.63** | +0.13 |
| SRXstab | +0.00 | +0.13 | +0.02 | −0.11 | −0.02 | −0.50 | **−0.20** |
| k2 | −0.02 | +0.03 | +0.01 | **+0.20** | −0.04 | −0.33 | **+0.64** |
| MgATP | −0.01 | −0.03 | −0.00 | **+0.08** | −0.03 | +0.08 | **+0.21** |

- **Activation dominates every Ca-side and attachment-side lever**, on every metric. The Ca-transient shape, the
  thin-filament speed and the series compliance each move the gains by ≤ 0.2. They are second-order, and so are
  their interactions (largest: activation × TF speed, ≤ 0.2).
- **The core dominates the energetic levers** (k2, MgATP, SRXstab).
- The direct check (`c_activation.csv`, one dose per lever):

| mechanism (dose) | metric | EHT (`t1`) | adult @ 0.84 act. | adult @ 0.60 | adult @ 0.40 | adult @ 0.25 |
|---|---|---|---|---|---|---|
| Ca amplitude ×0.8 | force % | −24 | −31 | −53 | −53 | −48 |
| | RT50 ms | **−24** | **−18** | +5 | +9 | +11 |
| ka ×0.5 | force % | −47 | −51 | −66 | −67 | −65 |
| | RT90 ms | **−38** | **−29** | +6 | +21 | +26 |
| tf_k_on ×0.85 | RT50 ms | −29 | −21 | +2 | +7 | +9 |
| Ca decay ×1.2 | RT50 ms | +28 | +25 | +13 | +10 | +11 |
| kstiff ×0.7 | force % | −32 | −33 | −36 | −37 | −35 |

  At the EHT's activation, the "adult" (with adult Ca shape, fast filament and stiff series element) behaves like the
  EHT. From 0.60 down it behaves differently, and almost independently of where in 0.25–0.60 it sits. **The break is
  the EHT's position near saturation, not the exact adult number**, so the result does not hinge on the activation
  estimate.

Why: at 84 % activation the twitch is a broad, flat-topped integral of a slow, very cooperative thin filament
(K_coop 20, effective n_H 5–7, EHT report §4). Anything that lowers activation takes the top off and the twitch gets
narrower. At 40 % the twitch follows the Ca transient's own decay, the peak is not flat, and lowering activation
mostly scales it down.

**The EHT operating point is extremely sensitive.** k_on ±10 % moves EHT activation from 0.73 to 0.89 and RT50 by
**−22 / +23 ms**. The measured between-well RT50 SD is 4.5 ms. Either the wells' Ca sensitivity is tightly uniform, or
the fitted EHT sits on a steeper part of the curve than the tissue does. In both cases the model says relaxation
times in this preparation are mainly a read-out of activation level.

## 3. Transfer maps over dose (`a2_transfer.csv`, `transfer_maps.png`)

Ratio transfer from `E_t1` to the adult corner `A_t1` (activation 0.40). The error is truth − ratio prediction, in
metric units, and in units of the control-well SD.

| mechanism | force | 10 %→peak | RT50 | RT90 | verdict |
|---|---|---|---|---|---|
| **Ca amplitude** ×0.6–0.9 | adult loss 2–3× the EHT loss (err −12…−28 pp) | ≤ 5 ms | **sign flips**: EHT −15…−27 ms, adult +5…+23 | sign flips, err +30…+79 ms | force: scale needed; times: **unsafe** |
| Ca amplitude ×1.15–1.5 | EHT +6…+11 % (ceiling), adult **+58…+124 %** | ≤ 4 ms | EHT +19…+66, adult 0…+30 | EHT +19…+68, adult −15…+9 | **unsafe** (the EHT inotropic ceiling hides the effect) |
| **Ca decay** (SERCA/PLB) ×0.7–1.5 | adult 2–5× larger (err ≤ 24 pp) | **≤ 12 ms** | same sign, adult ≈ ⅓–½ of the EHT | same sign, ≈ ½ | times: **direction safe, magnitude ≈ ×0.4**; rise safe |
| **ka** (mavacamten-like) ×0.35–0.85 | adult loss 1.3–2× (err −14…−21 pp) | ≤ 7 ms | **sign flips**: EHT −10…−36, adult ≈ 0 | **sign flips**: EHT −13…−44, adult +4…+30 | **unsafe** for times |
| ka ×0.1–0.2 | −92/−82 vs −95/−90 (err ≤ 8 pp) | ≤ 5 ms | flips | flips | force safe at ≥ 80 % loss |
| **SRXstab** ×1.25–3 | adult loss 2–9× | ≤ 20 ms | EHT −5…−44, adult ≈ 0 | flips | **unsafe** (and core-dependent, §4) |
| **k2** (ADP release) ×0.5–0.85 | adult gain 2–3× (+20…+91 vs +8…+29) | ≤ 9 ms | same sign, adult larger | same sign | scale needed; core-dependent |
| **MgATP** 2 / 0.5 mM | EHT **+19 / +10 %**, adult **−8 / −63 %** | err −10 / −74 ms | EHT 0 / +60, adult +18 / +64 | | **unsafe**: sign of force flips |
| tf_k_on / k_off (de/sensitisers) | adult 2–15× | ≤ 5 ms (moderate dose) | **sign flips** for desensitisation | flips | **unsafe** |
| **kstiff** (per-head force) ×0.5–0.85 | −54/−32/−16 vs −58/−37/−19 (**err ≤ 5 pp**) | ≤ 3 ms | ≤ 3 ms | ≤ 0.3 ms | **safe** |
| k1 (Pi release) | ≤ 6 % in both | 0 | 0 | 