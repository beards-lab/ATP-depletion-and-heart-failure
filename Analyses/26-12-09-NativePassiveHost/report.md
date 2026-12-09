# Can the walls of the heart model carry the passive stress we measured, and what does that do to its sarcomere lengths?

*2026-12-09* · seven skinned mouse trabeculae (relaxed, 100 s ramps) and the 19 fitted animals of the P21 rat host
**Status:** done   **Issue:** #83
**Branch / commit:** `83-native-passive`   **Builds on:** [`TriSegCaPlan`](../TriSegCaPlan/report.md) (the measured static passive is 6 times the host's at the host's end-diastolic length, and it does not depend on Ca)
**Authors:** Claude (AI agent) · **Reviewed by:** — · **Last rewritten:** 2026-12-09 (#83)

## Question

The host (the published rat whole-heart model we put the cross-bridge model into) has its own soft passive law, on a sarcomere-length scale it assumes rather than measures. Can its walls carry the static passive stress measured on our own preparations instead, and how must the host be re-scaled so that it still fills at the same pressures?

## Answer

- **The native static passive** is `21.59·(L − 1.51)^5.13` kPa (L = sarcomere length in µm). It follows the mean of the seven preparations to 0.06 kPa on 1.97–2.23 µm.
- **Put into the host as it is, it is too stiff:** 8.6 times (range 5.9–16) the host's passive LV pressure at end-diastolic volume.
- **One number repairs it: every sarcomere length × 0.905** (the length factor λ; 0.904–0.913 over the 19 animals). The passive LV pressure at end-diastolic volume is then within 0.3 % of the host's for Nx51, the animal the harness runs on, and within 0.007 kPa for every animal (median error 3.7 %).
- **End-diastolic LV sarcomere length** moves from 2.16 µm (1.89–2.30) to 1.96 µm (1.71–2.08). Rat in vivo, inferred: 1.75–1.90 µm (Pearson et al., Biophys J 2007).
- **In the beating harness** (10 beats, Nx51) the re-scaled heart keeps the end-diastolic pressure (0.75 against 0.75 kPa) and the peak pressure (8.0 against 7.9 kPa).

**Prediction** (from the issue's Plan): a three-parameter re-scaling would be needed → did not hold; one parameter is enough.

## What it changes

The harness has two new options, both off by default: `nativeStatic` (use the native law) and `lam` (the factor λ). **Decision asked:** adopt λ = 0.905 with the native static passive as the starting point for the Ca-dependent viscous passive (the next step, #85). I recommend yes. The alternative, the native passive on the un-scaled host, halves the LV volume in the harness.

## Key figure

![Sarcomere lengths × 0.90 put the measured passive on the host's passive pressure–volume relation](figures/host_rescale_pv.png)

Black is the host's own passive relation, dashed blue the native law without re-scaling, red the native law with every length × 0.904.

## Main caveat

The passive data cover 1.91–2.31 µm. In 18 of 19 animals the re-scaled LV shortens below that in systole (median minimum 1.70 µm). The law is an extrapolation there, and the length at which it reaches zero stress (1.51 µm, taken from the host) is an assumption, not a measurement.

---

## Details

### Method

- **Passive data.** Seven skinned mouse trabeculae, relaxed with the cross-bridge inhibitors PNB and mavacamten, stretched from 0.95 to 1.18 of their reference length in 100 s (`data/PassiveCaSrc2`). Loading, baseline and the length-to-sarcomere-length map are those of the earlier background analysis (`TriSegCaPlan`). `scripts/fitNativePassive.py` fits the law of the cross-bridge model's own passive slot, `k·(L − Lsc0)^γ`, to the mean curve on the range all seven cover.
- **Passive pressure–volume relation.** `Organ/hostP21PassivePV.m` solves the host's geometry with passive wall stress only, both ventricles filled together from 0.6 to 1.15 of their end-diastolic volumes. No cross-bridge run is involved.
- **Re-scaling.** `Organ/hostP21Rescale.m` multiplies every sarcomere length by a factor λ. In the host a common factor on the reference sarcomere length and one on the reference wall areas are the same thing, so this is one parameter, not two. `scripts/RunHostRescale.m` fits λ on the LV relation of each of the 19 animals; the RV is then a prediction. The host's RV is twice as stiff as its LV in the 12 hypoxic animals; that ratio is kept.
- **Closed loop.** `scripts/RunClosedLoopCheck.m` runs the harness for 10 beats on Nx51 in three arms: host passive; native passive with λ = 0.904 (arm A); native passive on the un-scaled host (arm B).
- Nothing in `Model/` or `params/` is changed.

### Results

**The law.** The zero-stress length `Lsc0` cannot be identified on 1.97–2.23 µm: fits with it pinned anywhere from 1.3 to 1.8 µm differ by 0.05 kPa in rms, against 0.27 kPa of scatter between preparations. It is pinned at 1.51 µm, the host's value. Preparations differ in amplitude from 0.29 to 1.59 times the mean law.

![The fitted law sits on the mean of the measured curves](figures/native_static_law.png)

| Sarcomere length (µm) | 2.0 | 2.1 | 2.2 | 2.3 |
|---|---|---|---|---|
| Native law (kPa) | 0.55 | 1.44 | 3.21 | 6.44 |
| Measured, mean (range), n | 0.58 (0.02–1.17), 7 | 1.43 (0.31–2.19), 7 | 3.16 (0.72–4.61), 7 | 9.41, 1 |
| Incumbent passive law (kPa) | 0.05 | 1.05 | 9.67 | 54 |
| Host law, on the host's scale (kPa) | 0.05 | 0.17 | 0.50 | 1.28 |

At 2.3 µm only one preparation was measured, a stiffer one than average; the law times that preparation's amplitude (1.44) is 9.3 kPa.

**The re-scaling.** λ is the same in every animal because both laws are steep power laws with the same zero-stress length: shortening by 9.5 % moves the native law onto the host's. Adding an amplitude as a second parameter brings the error at end-diastolic volume below 0.3 % in all 19 animals, with amplitudes of 0.35–1.30, inside the spread of the preparations. It is not needed: the one-parameter error is large in relative terms (up to 26 %) only where the host's passive pressure is itself negligible (0.009 kPa). The RV of the normoxic animals is predicted to 6 % (−1 to 19 %). In the hypoxic animals the host's passive RV pressure is below 0.0005 kPa, so there is nothing to reproduce.

**Sensitivity on Nx51** to what the passive data leave open:

| Native law variant | λ | Error at end-diastolic volume | LV end-diastolic length (µm) |
|---|---|---|---|
| As fitted (zero-stress length 1.51 µm) | 0.904 | 0.3 % | 2.04 |
| Zero-stress length 1.3 µm | 0.898 | −5.1 % | 2.02 |
| Zero-stress length 1.8 µm | 0.924 | 34 % | 2.08 |
| Softest preparation (× 0.29) | 0.955 | −7.6 % | 2.15 |
| Stiffest preparation (× 1.59) | 0.888 | 4.1 % | 2.00 |

So λ is 0.89–0.96 whatever is assumed, and the end-diastolic length 2.00–2.15 µm for this animal.

**In the host, most of the end-diastolic pressure is not passive.** At end diastole of the host's own beat the passive law carries a median of 25 % (1–41 %) of the LV wall stress; the rest is cross-bridge force that has not relaxed. The host's passive relation gives 11 % (1–39 %) of its end-diastolic pressure. This was not expected, and it means "reproduce the host's filling" has two readings:

- **A, used above:** reproduce the host's *passive* relation. λ = 0.905.
- **B:** let the native passive alone carry the host's whole end-diastolic pressure. Then λ = 1.00 (0.95–1.09): no re-scaling, and the end-diastolic length stays at 2.18 µm (1.90–2.29).

![Left: LV sarcomere length over the beat, host and both re-scalings. Right: the passive part of the host's end-diastolic pressure](figures/host_rescale_sl.png)

**The closed loop decides for A.** Mean of beats 6–10 on Nx51:

| Arm | End-diastolic volume (µL) | End-diastolic pressure (kPa) | Peak pressure (kPa) | Stroke volume (µL) | LV end-diastolic length (µm) |
|---|---|---|---|---|---|
| Host passive | 45.9 | 0.75 | 7.9 | 21.5 | 2.31 |
| A: native, λ = 0.904 | 50.7 | 0.75 | 8.0 | 22.2 | 2.04 |
| B: native, host as it is | 22.3 | 1.05 | 7.6 | 19.9 | 2.07 |

In arm B the LV holds half the volume and is still emptying at beat 10 (38 → 20 µL), because the cross-bridge model, like the host's, keeps about 1 kPa of active stress at end diastole on top of the stiffer passive.

![Arm A keeps the loop of the host-passive harness; arm B loses half the LV volume](figures/closed_loop.png)

**Acceptance.** (1) The law is inside the range of the preparations at 2.0, 2.1 and 2.2 µm; at 2.3 µm one preparation exists. (2) With the options off the harness is unchanged: `Organ/Tests/TestOrganParity.m` passes all three parts (host block 9·10⁻⁴ kPa, wall against the model 0.03 kPa, wall against the open-loop probe 0.04 kPa). (3) Passive pressure at end-diastolic volume within 5 %: 0.3 % for Nx51; 10 of 19 animals with one parameter, 19 of 19 with two.

### Other caveats

- **Static only.** The measured passive rises 2.1 times above its static value on a stretch at 2.3 lengths/s when relaxed, and the host fills at up to 2.1 lengths/s. The viscous, Ca-dependent part is not in this law.
- **The harness has no steady beat** (a slow 20-beat oscillation was found when it was built). The three arms are compared over the same 10 beats from the same start, not at a periodic state. Arm A alternates more from beat to beat (end-diastolic pressure 0.62–0.84 kPa) than the host-passive arm.
- **Species and preparation.** Adult mouse skinned trabeculae against rats at postnatal day 21 in vivo.
- **End-diastolic length is 0.06 µm above the in-vivo range** in the median animal; 7 of 19 animals fall inside 1.75–1.90 µm. That range is itself inferred, in adult rats.
- The length-to-sarcomere-length map of the passive data is fitted per preparation, not measured per file.

### Next steps

- [ ] Add the Ca-dependent viscous passive to the re-scaled host (the existing issue #85), and re-fit λ with it.
- [ ] Why the cross-bridge walls keep about 1 kPa of active stress at end diastole in the harness, as the host's own sarcomere does: diastolic Ca level, the gate, or the rates.

### Reproduce

```
python -I Analyses/26-12-09-NativePassiveHost/scripts/fitNativePassive.py                            # 5 s; needs data/PassiveCaSrc2
matlab -batch "run('Analyses/26-12-09-NativePassiveHost/scripts/RunHostRescale.m')"                  # 2 min; needs ../Multiscale-Hx-P21-Model
matlab -batch "run('Analyses/26-12-09-NativePassiveHost/scripts/RunClosedLoopCheck.m')"              # 21 min
matlab -batch "run('Organ/Tests/TestOrganParity.m')"                                                 # 3 min
```
