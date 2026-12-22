# Relative transfer of EHT drug/intervention effects to a healthy human twitch model — approach (v2, after review)

2026-10-22. Worktree `C:\home\git\ATP-wt-eht`, branch `EHTRelativeTransfer` (from `93d45df`: Ca layer, HumanTwitch
fits, `params/human_twitch_*.m`). v1 was reviewed independently (a separate agent that read the plan and the code,
not my conclusions); §8 lists what changed and why.

## 0. The proposal being tested

The hiPSC-EHT is immature and heterogeneous, so we do not try to make the model *be* an EHT. Instead:

1. Fit a "healthy adult human" twitch model (adult Ca transient + humanised cross-bridge core).
2. Measure in the EHT a relative change of a twitch metric under an intervention, `r = m_drug/m_baseline`.
3. Predict the healthy effect as `m_adult,drug ≈ r·m_adult,baseline`.

Claim to test: "this holds as long as the response is linear".

## 1. Formalisation

A twitch metric `m(θ, C)`: θ = the mechanism a drug acts on, C = the context (Ca transient, thin-filament
sensitivity and speed, cross-bridge core, series compliance). A drug is a perturbation of θ with magnitude f.
`L_C(f) = log m(f, C) − log m(1, C)`. Ratio transfer predicts `L_A(f) = L_E(f)` (A adult, E EHT).

What is actually required is that the **transfer map** `T: L_E ↦ L_A` (traced by sweeping f) is the identity
over the range of effects that matter. Three outcomes:

- **identity** → ratio transfer is safe;
- **monotone, not identity** (to first order, slope `S_A/S_E ≠ 1`) → transfer needs a context-specific gain,
  which only a model can supply;
- **non-monotone or sign-changing** → no transfer of any form from this metric alone.

Linearity in dose is neither necessary nor sufficient: two equally curved dose curves transfer perfectly; equal
local gains with different curvature do not. The real conditions are

- **(G) gain/curve invariance** — the same mechanism moves the metric by the same amount along the whole dose
  range in both contexts. Fails when the metric's sensitivity depends on where the tissue sits on a nonlinearity
  that differs between EHT and adult (activation on the steep force–Ca curve; Ca-limited vs XB-limited
  kinetics; the Ca-transient "floor" under every time metric). Fails even for small doses.
- **(M) mechanism invariance** — the same drug exposure produces the same Δθ. Doubtful for upstream targets
  (ICaL block → transient: EHT is ICaL/NCX-dominated; iso cannot act on ssTnI) and not guaranteed for sarcomere
  targets (mavacamten's SRX effect depends on MyBP-C state and thick-filament maturity; free drug fraction differs
  between medium and plasma). If `Δθ_A = κ·Δθ_E`, the error is the transfer-map error evaluated at κ·f; the model
  cannot measure κ, so it is reported as a scan.
- **Heterogeneity** — a ratio cancels between-tissue variation only if that variation is a pure output scale
  (σ: cross-section, myocyte content). Variation in a context factor changes the gains and does not cancel.

Ratio vs difference: both are reported. For times, `t = t_Ca + lag`: an intervention acting on the lag is diluted
by `lag/t` differently in each context, so neither ratio nor difference transfer is right by default.

## 2. Metrics (offset-free)

The Mantarray stimulus record is **not synchronised** with force (offset fitted), so stimulus→peak TTP is not a
data metric. Use: peak developed force `Fpk`, **10 %→peak**, **RT50**, **RT90** (from peak), **W50**; model-only
diagnostics: peak time from Ca onset, Ca-peak→force-peak lag, ATP/head/beat, diastolic force. Peak by parabolic
interpolation, crossings by linear interpolation on a 2 ms grid (`twitchMetricsI.m`). 3 beats per run (2 s
diastole first); convergence checked against 10 beats on the slowest levers. Errors are reported in metric units
(ms, % force); tolerances are tied to data noise: between-well SD of the 15 Plate 6 controls (per metric) and the
template SEM, not to a fixed 5 ms / 5 pp. Gain ratios are not reported where the EHT gain is below noise
(e.g. k1 on force); use `S_A − S_E` there.

## 3. Contexts: factorial, not a ladder

Order-dependent one-at-a-time attribution is replaced by a **2⁵ factorial** (32 contexts) on the EHT-fit side and
the adult side of five factors, analysed as main effects + two-way interactions:

| factor | EHT level (−) | adult level (+) | basis |
|---|---|---|---|
| **Ca shape** | hiPSC risedecay (TTP ~93 ms, peak→50 % 186) | adult LV risedecay τr 18 ms, t50 210 ms, h 2.8 (TTP ~70, peak→50 % ~150) | `HumanTwitch/literature_ca_transient.md`; levels kept (only `k_on·Ca` matters) |
| **activation** (twitch peak / saturating developed force) | as fitted (~0.8) | 0.40 (re-targeted by `k_on` *after* every other factor is set) | adult intact twitch ≈ 25–50 % of max (*estimate*; scanned 0.25–0.6 on A_full) |
| **thin-filament speed** | as fitted | `k_on` and `k_off` ×2 together (same steady sensitivity; cTnI faster dissociation than ssTnI) | Davis 2007 direction, magnitude *estimate*; `k_off` alone would also move sensitivity (confound in v1) |
| **cross-bridge core** | `t1_isoT` | `s3_free` (and the reverse assignment is the other corner) | the two equally good EHT cores differ in attachment (×0.36), kSE (×0.44), SRX reserve; tests whether *core* differences break transfer |
| **series compliance** | core's fitted kSE (absorbs the compliant posts) | kSE ×2 (stiffer: no post) | every EHT fit wanted a softer series element (×0.44–0.78); magnitude *estimate* |

SL (2.0 → 2.2) is dropped: the twoState gate has no length-dependent activation, so SL acts as an overlap scale ≈ σ.

**EHT ensemble E** (the read-out's own uncertainty): `t1_isoT`, `s3_free`, `s3_free_c` (fast-cycle/slow-SRX family,
where energetic levers flip sign), `t1_caFast` (fast-edge Ca shape refit). `t1_caSlow` is excluded (out of the
humanising corridor: net ×3.8, 12 ATP/head/beat) and reported only as a stress case. **Heterogeneity set**: the
per-well spread of the 15 controls (10 %→peak, RT50, RT90 SDs) mapped to `k_on` and Ca-decay perturbations of
`t1_isoT` that reproduce ±1 SD.

The adult side is a *probe of sensitivity to context*, not a validated adult model; scripts take a context spec
so the pipeline can be re-run on the other thread's adult fit unchanged.

## 4. Mechanisms and doses (effect-space windows)

Levers from `DrugTargets/drugLevers.m` (copied): `CaAmp`, `CaDecay`, `ka`, `SRXstab`, `k2`, `tf_kon`, `tf_koff`,
`kstiff`, `k1`, `MgATP`. Grids widened to cover the readings real drugs need (ka to ×0.1, SRXstab to ×10,
`tf_koff` ×0.5–2). Dose windows are reported in **EHT effect space** (ΔF −10 … −90 %, Δtime ±10…±60 ms), not in
lever factors.

## 5. Experiments

- **X1 local gains (factorial)**: `S = ΔL/Δlog f` at ×0.85/×1.18 for every lever × metric × 32 contexts. Main
  effects and interactions of the five factors on `S` → which context factor breaks transfer for which lever and
  metric. Classification table: transfer-safe / scale-needed / sign-unsafe.
- **X2 transfer maps**: full dose curves on E (4 fits) and on the adult corner (+ activation scan 0.25–0.6 on
  it); plot `L_A` vs `L_E`; ε(effect size) in metric units vs data noise.
- **X3 EHT robustness**: spread of `L_E` across E and the heterogeneity set vs the spread of `L_A − L_E`. If the
  EHT read-out is robust but transfer fails, the problem is context (G), not EHT noise.
- **X4 mechanism-informed transfer, prediction-identifiability**: for an EHT observation `L_obs` (multi-metric),
  every lever hypothesis consistent with it on every E member is carried to A; report the spread of adult
  predictions (linear version `P_A = S_A S_E⁺ L_obs`, uncertainty = `S_A` on `null(S_E)` + measurement noise).
  Synthetic recovery with noise and unknown offset; then the **mavacamten force-only dose curve** as a
  *demonstration* (ka vs SRXstab readings → adult force predictions vs the naive same-% transfer).
- **X5 numerics**: 3 vs 10 beats on slow levers; RelTol 1e-3 vs 1e-5 on the weakest time gains.

The Plate 6 iso-signature wells are **not** used as a test: their selection used the iso signature itself
(circular), there is no within-tissue baseline (σ does not cancel), they beat spontaneously at 0.26–0.61 Hz, and
the 24 h exposure does not match the flat acute Prism response. At most they illustrate shape-only readings.
There is no adult human outcome in this repo, so nothing here *validates* transfer against adult data; literature
adult responses (iso on non-failing human trabeculae; mavacamten on human myocardium) are named as the external
check to do next.

## 6. Cost

≈ 6–10 s per twitch (3 beats, diagnostics on a 2 ms grid). X1: 32 × (1 + 2×10) ≈ 670 runs + 32 activation
calibrations (~8 runs each) ≈ 940 runs. X2: ~5 contexts × 10 levers × ~8 doses ≈ 400 runs. Total ~1 h on a
5-worker pool.

## 7. Known limits

No adult data; prescribed Ca (no EP, no troponin buffering feedback, so (M) for Ca-handling drugs is untestable
here); isometric boundary (EHT auxotonic; kSE is the only proxy); no length-dependent activation; force–frequency
not modelled (EHT negative/flat vs adult positive FFR matters for iso and use-dependent diltiazem); activation level
of the adult twitch is an estimate (hence scanned).

## 8. Changes from v1 (review)

| v1 | v2 | why |
|---|---|---|
| "linearity" as the condition | transfer-map equality; linearity neither necessary nor sufficient | equal curvature transfers; equal slopes with different curvature do not |
| stimulus→peak TTP | offset-free 10 %→peak, RT50, RT90, W50; interpolated | stimulus not synchronised: an unknown offset biases ratios |
| gain ratio everywhere | absolute ε, both ratio and difference; no ratio where `S_E` ≈ 0 | ratio ill-conditioned near zero effect |
| cumulative A1→A4 ladder | 2⁵ factorial with interactions, core axis added | strong activation × Ca-shape interactions make a ladder order-dependent |
| `k_off` ×2 then `k_on` for activation | speed (`k_on`,`k_off` together) and activation separate, activation re-targeted last | v1 confounded sensitivity and speed |
| SL 2.0 → 2.2 | dropped | acts as an output scale in this gate |
| E without the fast-cycle family | `s3_free_c` added; `t1_caSlow` out of corridor | energetic levers flip sign between families |
| ±15 %/±10 % heterogeneity | from the per-well spread of the 15 controls | data-calibrated |
| X5 "infer Δθ, apply" | prediction-identifiability across hypotheses × E members | Δθ is not identified; the adult prediction may still be |
| Iso wells / mava as tests | demonstrations only; external literature checks named | circular selection, no within-tissue baseline, no adult outcome |
| ×0.5–2 grids, tolerance 5 ms/5 pp | wider grids, effect-space windows, noise-tied tolerances | real readings need ka ×0.1, SRXstab ×6 |
| 2 beats | 3 beats + 10-beat check | slow SRX levers |
