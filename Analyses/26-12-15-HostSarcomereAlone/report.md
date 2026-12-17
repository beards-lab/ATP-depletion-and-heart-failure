# Is the host's Tewari-lineage sarcomere really that fast? The host sarcomere in TriSeg and alone

Issue: #130 · 2026-12-15 · Authors: drafted by Claude (AI agent) for Filip Ježek · Status: findings, nothing refitted · Last rewritten: 2026-12-17

## Bottom line

**Question.** The host heart model (`beards-lab/Multiscale-Hx-P21-Model`, a three-wall TriSeg heart of a 21-day-old rat) ejects with its own sarcomere model, a moment-based cross-bridge model in the line of Tewari 2016. Our cross-bridge model loses its force at ejection onset on the same beat. Is the host's sarcomere really that fast, or does TriSeg make the wall behave differently from the sarcomere alone?

**Answer.** It is the sarcomere, and it is that fast. TriSeg adds nothing.

- The host's sarcomere, run alone on the LV wall's stored length and calcium, reproduces the wall's cross-bridge stress to **0.4 %** of its peak.
- In the beat the LV wall shortens at up to **13.8 muscle lengths per second** (ML/s; 1 ML = 2.0 µm of sarcomere) and still carries **94 %** of the stress of the same sarcomere held at constant length.
- Alone at saturating calcium it keeps **87 %** of its isometric force at 2 ML/s and 72 % at 4 ML/s. Baker's trabeculae keep 32 % and 11 %; our model 28 % and 10 %.
- The reason: its cross-bridges hardly detach when they are dragged. Force falls with the **distance** shortened (zero after about 0.26 µm) rather than with speed, so no unloaded velocity can be read.
- On Baker's protocols it follows the staircase, cannot go slack, and **stops integrating** in the ktr protocol and at the fourth slack release.

![Force against shortening velocity](figures/force_velocity.png)

**What it changes.** Rates alone will not make our model eject on this beat. The host's beat puts the whole stroke into a 15 ms burst that only a sarcomere without a force–velocity limit can follow. Decision asked: whether the validation on the host's fits should keep the host's circulation as it is (see *Next steps*).

**Main caveat.** The host runs at in-vivo rates (37 °C) and has no temperature parameter; Baker's rig ran at 21 °C (the PI's word, 2026-12-17). Every comparison with Baker's data below carries that 16 °C mismatch, and species and age as well (21-day rat against adult mouse).

## The model and its lineage

Only the last model of this line is run here.

| Model | Where | What it is |
|---|---|---|
| Tewari et al. 2016 (*J Mol Cell Cardiol*, doi:10.1016/j.yjmcc.2016.04.003) | `beards-lab/CrossBridgeMATLAB` | Three attached states, each carried as three moments of its strain distribution. Saturating calcium only, 17 °C with Q10 factors, ATP, ADP and phosphate explicit. Fitted to quick-release force–velocity data. |
| Marzban et al. 2020 line | `beards-lab/Rat-Cardiac-Energetic`, `beards-lab/cross-bridge-model` | The same moment equations with a calcium-activated thin filament and a super-relaxed state, inside TriSeg with an energetics model. Adult rat. |
| **P21 host** (this report) | `beards-lab/Multiscale-Hx-P21-Model` @ 80f86d3 | The same equations in three walls, rat at postnatal day 21, in-vivo rates. Already the host of our TriSeg harness. |

The wall of the host (`model/model.m`) and its stand-alone sarcomere (`XB_model/model_xb.m`) carry the same equations. The stand-alone file's default values are not those of the fit (its phosphate constant is in other units), so here the stand-alone file is called with the values of the TriSeg fit of animal Nx51 (`scripts/hsPars.m`). Nothing is copied from the host and no host file is changed.

One number of the lineage matters below. The detachment rate of the last attached state rises with the square of its strain, with a coefficient `alpha3`. The host sets it to `0.1*59.3` = 5.93 per µm². The adult-rat code (`Rat-Cardiac-Energetic` @ a7cba02) uses the same 5.93; the 59.3 appears only in the host's own expression, and where it comes from is not recorded. For a head dragged 0.1 µm detachment is then only about 5 % faster than at rest.

## Method

- **TriSeg.** The host's stored run of Nx51 (325 beats per minute, one beat 185 ms) is read, not re-run: sarcomere length, cross-bridge stress and calcium per wall, at 1 ms. Its two stored beats differ by 0.3 % of the peak stress.
- **Replay.** The sarcomere alone is driven by each wall's stored length and the host's calcium transient for 10 beats, with the host's metabolite levels (ATP 8, ADP 0.05, phosphate 1.3 mM). The last beat is compared with the stored wall. The length is prescribed here; the closed loop, where our model sets the length itself, is #135.
- **Matched activation.** The same calcium transient with the length held at the length the wall has at its fastest. The stress ratio at that instant is what the shortening costs.
- **Force–calcium** at 2.2 µm gives the saturating calcium: 10 µM (99 % of the plateau; half force at 0.88 µM).
- **Force–velocity**, saturating calcium: constant-velocity ramps ending at 2.0 µm, force read at the end as our objective does, from 2.2 µm (0.1 ML of travel) and from 2.4 µm (0.2 ML); and releases to a constant load (Tewari's protocol).
- **Baker's protocols.** The length signals of the 03/27 8 mM records (ktr, staircase, slack + re-stretch) are imposed on the sarcomere at saturating calcium with bench metabolites (ATP 8 mM, no ADP, no phosphate). Our model `robust1_seed` goes through the same records with the runners of the objective. Each trace is divided by its own isometric force before the first length change.
- "Force" of the host sarcomere is the stress in its series spring, which is what a transducer reads. The spring is stiff (6667 kPa/µm), so sarcomere and contractile lengths differ by about 0.03 µm at full force.

## Results

### In TriSeg the wall is the sarcomere

| Wall | Replay against stored stress | Peak shortening | Stress at that instant, shortening / length held | Burst: duration, distance |
|---|---|---|---|---|
| LV | 0.43 % of peak | 13.8 ML/s at 24.5 ms | 24.2 / 25.7 kPa = 94 % | 15.1 ms, 0.247 µm (0.123 ML) |
| Septum | 0.12 % | 8.3 ML/s | 8.5 / 8.3 kPa = 102 % | 19.3 ms, 0.197 µm |
| RV | 0.31 % | 11.4 ML/s | 21.5 / 22.2 kPa = 97 % | 16.8 ms, 0.232 µm |

The whole stroke is one burst: the LV sarcomere goes from 2.25 to 2.00 µm between 19 and 34 ms and is nearly isometric afterwards. Force is lost over the burst, not at its fastest point: at the end of the burst the LV wall carries 19.6 kPa, 47 % of the held-length twitch (septum 59 %, RV 50 %).

![LV wall in the beat](figures/triseg_beat_LV.png)

Activation in the beat is partial. The LV cross-bridge stress peaks at 24 kPa, against 171 kPa for the same sarcomere isometric at saturating calcium and 2.2 µm.

### Alone: force follows distance, not speed

Cross-bridge force over isometric force, saturating calcium, host metabolites (bench metabolites agree within 0.05):

| Velocity (ML/s) | 1 | 2 | 4 | 8 | 13.8 |
|---|---|---|---|---|---|
| Host sarcomere, after 0.1 ML | 0.95 | 0.87 | 0.72 | 0.59 | 0.53 |
| Host sarcomere, after 0.2 ML | 0.95 | 0.87 | 0.66 | 0.21 | −0.18 |
| Our model, after 0.1 ML | 0.63 | 0.28 | 0.10 | 0.02 | |
| Baker data, 8 mM ATP | 0.66 | 0.32 | 0.11 | | |

- Up to 2 ML/s the two travel distances agree, so this is a steady force–velocity relation, and it is far flatter than the data.
- Above about 4 ML/s the force depends on how far the sarcomere has gone. After 0.1 ML it is still 0.43 of isometric at 30 ML/s; after 0.2 ML it crosses zero at 10.5 ML/s. There is no steady unloaded velocity to report.
- Why: an attached head carries force until it has been dragged 0.26 µm (the model's stroke force divided by its stiffness), and heads detach at about 134 per second whatever their strain. Force therefore lasts about 7 ms or 0.26 µm, whichever ends first. The LV burst is 0.25 µm in 15 ms.
- Releases to a constant load give no steady velocity either: at zero load the sarcomere moves at 28 ML/s after 1 ms, and after 3 ms a state probability is negative. At half load the run stays valid but the velocity oscillates.

### Baker's protocols

![Baker's protocols](figures/baker_protocols.png)

| Protocol | Host sarcomere, unchanged | Data | Our model |
|---|---|---|---|
| Staircase, force at the end | 1.18 | 1.21 | 1.33 |
| Staircase, first 1 % step: peak, then settled | 1.03, 1.02 | 1.11, 1.03 | (overshoots) |
| Slack, lowest force after the first release (7 %) | 0.42 | 0 | 0 |
| Slack, releases completed | 3 of 5 | 5 | 5 |
| ktr, redevelopment rate | none: run stops | 47.8 /s | 46.2 /s |

- **Staircase.** The levels are right and the transients are missing: no overshoot at the steps.
- **Slack.** The sarcomere cannot go slack. After a release its heads push back. From the third release (11 % of length) a state probability is negative, the fourth (13 %) takes the force to −0.48 of isometric, and the run stops at the re-stretch that follows it.
- **ktr.** The 20 % release takes the force to −0.45 of isometric and the run stops 9 ms into the protocol, before the re-stretch.
- **Why it stops.** Recruitment from the super-relaxed state is multiplied by `1 + kforce × stress`. Below a cross-bridge stress of −0.86 kPa the factor is negative, the recruited fraction falls below zero, attachment turns negative and the thin-filament state diverges. Earlier still, the truncated moment equations give negative state probabilities.
- **Diagnostic arm.** With that recruitment frozen at its isometric value the runs complete, but the ktr trace swings between −6.4 and +6.3 times isometric force. It is shown in the figure only to confirm the cause. It is not the host's model.
- **The third release, zoomed** (fourth panel, added in the review of 2026-12-17). The host's force falls to 0.14 of isometric and never reaches zero; the data and our model are slack for about 10 ms. At the re-stretch the host shows no overshoot (first peak 0.97 of the steady force, data 1.12, ours 1.09). Then its force dips to 0.13 of isometric 29 ms after the re-stretch starts, where the data stay above 0.83 and our model above 0.80.
- Our model was missing from the slack panel until this version: its trace was divided by a mean over a window in which the solver had stored no point. Nothing else in the figure changed.

### The objective's features

![The objective's features for the host, the data and our model](figures/feature_comparison.png)

The slack features come from `extractSlackAttributes`, the function our objective uses, applied to three traces of the same 03/27 8 mM record: the data, our model and the host sarcomere, unchanged. The host's record is cut before the fourth release, where its run stops, so it has three points. Force features are divided by each trace's own steady force. The last panel repeats the force–velocity curves up to 8 ML/s. The host gives no ktr feature, because that run stops.

| Feature, releases 1, 2, 3 | Host sarcomere | Data | Our model |
|---|---|---|---|
| Slack time (ms) | 0, 0, 0 | 4.9, 7.3, 10.0 | 5.6, 8.4, 10.9 |
| Redevelopment rate after the release (/s) | 97, 61, 46 | 51, 49, 49 | 45, 45, 45 |
| Redevelopment amplitude / steady force | 0.87, 0.85, 0.82 | 0.86, 0.82, 0.77 | 0.80, 0.75, 0.70 |
| Re-stretch: first peak / steady force | 0.99, 0.98, 0.97 | 1.19, 1.17, 1.12 | 1.16, 1.13, 1.09 |
| Lowest force in the 100 ms after the re-stretch / isometric | 0.75, 0.51, 0.13 | 0.85, 0.84, 0.83 | 0.80, 0.80, 0.80 |
| Recovery rate after the re-stretch (/s) | 134, 139, 152 | 44, 48, 45 | 44, 46, 49 |

- **Only the amplitude of redevelopment is alike.** Every other feature of the host is outside the range the data and our model share.
- **The host's redevelopment rate depends on the size of the release** (97 to 46 /s over three releases). In the data and in our model it is flat near 45 to 50 /s.
- **The re-stretch is where the host differs most:** no overshoot, a dip that deepens with each release, and a recovery three times faster than measured.
- **Limit of the extraction.** Its windows are set for the data. The host's dip bottoms 28 to 29 ms after the re-stretch starts, later than the window of the valley feature, so the panels *valley* and *second peak* show the host's force at the end of that window (0.90, 0.79, 0.63). The table row above is the minimum read from the trace instead.

## What this means for our work

1. **The host's beat was fitted with a sarcomere that has no force–velocity limit over a burst of this size.** The circulation of the host (valve resistances, no inertance) lets the ventricle empty in 15 ms because nothing in its sarcomere resists that.
2. **Our model's loss of force at ejection onset is therefore expected.** The earlier analysis of rate scaling (#98) found that with all rates times 6.5 the mean stress over early ejection (20–40 ms) comes close to the host's: 18.0 against 20.3 kPa. That mean is a dip to 9 kPa followed by a rebound, not a force held while shortening. With Baker's velocities stretched by the same 6.5, the data would keep 30 % of isometric force at 13.8 ML/s, against the wall's 94 %.
3. **Matching the host's volumes with our model on the host's circulation asks our sarcomere to do what the data say muscle does not do.** The validation on the host's fits (#99) and the missing steady beat (#105) should be read with this in mind.

## Caveats

- Temperature, species and age, as in the bottom line. A rate factor moves the velocity axis but not the distance dependence.
- The isolated runs use saturating calcium; the beat does not. The matched-activation run is the fair comparison for the beat.
- The length-held reference is held at the length of peak shortening, so before that instant it has less filament overlap than the wall had. That is why the septum reads 102 %.
- The stored beat is sampled at 1 ms. Velocities come from the replay (0.05 ms), which agrees with the stored samples to 0.1 %.
- The host's working copy on this machine has an uncommitted edit in `model/model.m` (diastolic calcium). It is not used: the stored run and `model_xb.m` are.

## Next steps

- **Recommended (decision):** for the validation on the host's fits (#99), choose between keeping the host's circulation, or re-fitting the two things that set the ejection burst (aortic valve resistance, and an inertance the host does not have) so that a sarcomere with a measured force–velocity relation can eject.
- Weaker ideas: repeat with `alpha3` ten times larger (the 59.3 in the host's expression) to see how much of the flat relation this one number sets; a 2 mM run.

## Reproduce

```matlab
run('Analyses/26-12-15-HostSarcomereAlone/scripts/RunHostSarcomere.m')    % host sarcomere, -> results/hostSarcomere.mat + log
run('Analyses/26-12-15-HostSarcomereAlone/scripts/RunOursOnProtocols.m')  % our model on the same records, -> results/ours.mat
run('Analyses/26-12-15-HostSarcomereAlone/scripts/PlotHostSarcomere.m')   % figures, burst numbers
run('Analyses/26-12-15-HostSarcomereAlone/scripts/PlotFeatureComparison.m')  % feature figure, -> results/features.mat
```

The host repository must sit next to this one (`../Multiscale-Hx-P21-Model`), or set `HOSTROOT`. The three protocol files of 03/27 must be in `data/`.
