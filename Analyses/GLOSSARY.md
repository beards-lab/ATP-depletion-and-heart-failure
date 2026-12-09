# Glossary

The terms that recur across the reports, each defined once in words. A report may use these
without defining them; anything else it defines at first use (see *Writing the report* in
[README.md](README.md)). Add a term here when it starts to come back in a second report, in the
same PR. Keep each entry to one or two sentences and name where it comes from.

| term | meaning |
|---|---|
| **cross-bridge model** | This project's model of the sarcomere: the probability of myosin heads over strain, in two attached states, with a super-relaxed pool, a series elastic element and a passive force (after Beard et al. 2022). Code in `Model/`. |
| **incumbent** | The parameter set currently taken as the best fit of the cross-bridge model to the 8 mM ATP data (`params/robust1_seed.m` since 2026-11-16). |
| **incumbent passive law** | The passive stress of the incumbent, `11297·(L − 1.80)^7.69` kPa with L the sarcomere length in µm. It was fitted on fast length changes at high Ca and is 3 times the measured static passive at 2.2 µm. |
| **static passive** | The passive stress that remains when the length is held or changed slowly (100 s ramps). In the skinned mouse trabeculae it does not depend on Ca. The fast, viscous part of the passive does. |
| **native static passive** | The static passive measured on seven skinned mouse trabeculae (relaxed, with the cross-bridge inhibitors PNB and mavacamten), written in the model's own passive law: `21.59·(L − 1.51)^5.13` kPa (`Organ/nativeStaticPassive.m`). "Native" = from this project's preparations, as opposed to the host's law. |
| **TriSeg** | The three-wall heart model of Lumens et al. (2009): LV free wall, septum and RV free wall as spherical caps whose midwall area gives the sarcomere length and whose wall stress gives the ventricular pressures. |
| **host** | The published whole-heart model the cross-bridge model is put into: the TriSeg heart with a lumped circulation fitted to rats at postnatal day 21 (repository `Multiscale-Hx-P21-Model`), with 19 fitted animals, 7 normoxic (`Nx…`) and 12 raised in hypoxia (`Hx…`). It has its own, simpler sarcomere model. |
| **host passive law** | The host's passive stress, `6.67·(L − 1.51)^7` kPa (RV twice that in the hypoxic fits), on the host's own sarcomere-length scale. |
| **host length scale** | The host does not measure sarcomere length. It assumes 2.0 µm at each wall's reference area, so its sarcomere lengths are known only up to a common factor; its data constrain stress against volume. |
| **harness** | The coupled model: the unchanged cross-bridge model in the three walls of the host, solved as one system (`Organ/`). It runs, but has no steady beat yet, so its pressures and volumes are not predictions. |
| **EDV, EDP** | End-diastolic volume and pressure: the ventricle's volume at its fullest, just before contraction, and the pressure at that instant. |
| **passive pressure–volume relation** | The ventricular pressure against volume when the walls carry passive stress only (no active force), both ventricles filled together. Computed from the host geometry by `Organ/hostP21PassivePV.m`. |
