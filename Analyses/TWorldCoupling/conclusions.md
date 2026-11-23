# T-World as the Ca source of the cross-bridge model

**Status:** implemented and measured, 2026-10-14. Branch `TWorldCoupling` (worktree
`C:\home\git\ATP-wt-tworld`), built on `HumanTwitch` = PooledTarget-8mM + the Ca layer
(`CaModel`/`CaInput`, `calciumActivation.m`). Off by default: `CaInput = 'tworld'` is one more
Ca source of the existing layer, `CaModel = 'none'` stays byte-identical (checked on
`ExampleHighATP` and `human_twitch_t1_isoT`: same `PU0`, max |ΔRHS| = 0 on four states;
`TestCaActivation` T2–T7 pass).

Reproduce: `run('Analyses/TWorldCoupling/RunTWorldCoupling.m')` (~2.5 min; cases cached in
`results/case_*.mat`). Table: [`results/tworld_coupling.csv`](results/tworld_coupling.csv).
Figures: [`results/tworld_coupling_human.png`](results/tworld_coupling_human.png),
[`results/tworld_coupling_marzban.png`](results/tworld_coupling_marzban.png).

---

## 1. What T-World is, and what "force feedback" it has

T-World (Tomek, Oxford; `ThirdParty/TWorld/README.md` for provenance) is a human ventricular
myocyte: 93 states (membrane voltage, Na/K/Ca/Cl handling, buffers, SR, RyR, CaMKII), with the
**Land 2017** contraction model inside (states 69–74: `XS, XW, Ca_TRPN, TmBlocked, ZETAS, ZETAW`).
Time in ms, concentrations in mM. At 1 Hz from its stored endocardial steady state:
cytosolic Ca **0.097 → 0.42 µM**, TTP **54 ms**, Land tension 19.6 kPa peaking at 168 ms;
RHS 78 µs, ~340 solver steps per beat, 0.8 s per beat standalone.

The only feedback from contraction to Ca is **troponin Ca buffering**:
`d(buffers_TnClow)/dt = Bmax_TnClow · dCa_TRPN/dt` with `Bmax_TnClow = 70 µM`, subtracted from
the cytosolic Ca balance. Land's tension `Ta` does not feed back on anything, and the length
`lambda = 1` is hard-coded (no length feedback). So "force feedback" = the Ca that the thin
filament holds.

## 2. Coupling options and what was implemented

All three are the same switch, `params.CaTworld.coupling`, resolved once by
`Model/tworldCaLayer.m` and read by `calciumActivation.m` (`params.ca.input = 4`):

| coupling | what runs where | extra states | Ca buffering by troponin | loop |
|---|---|---|---|---|
| `'signal'` | T-World runs standalone for one beat in `getParams` (`modelRunner`, 0.8 s); its Ca is a periodic 0.25 ms table (`sigLookup`, Hermite) | 0 | Land's (T-World's own) | open |
| `'land'` | T-World's 93 states are appended to `PU` after the thin-filament state and integrated by `ode15s` together with the cross-bridge ODE; `[Ca]_i` (state 8) drives the thin filament | 93 | Land's | open (validation of the embedding) |
| `'xb'` | as `'land'`, but the flux into T-World's TnC buffer is **this model's thin filament**: `Bmax_TnClow · dA/dt`, `A` = permissive fraction (`1 − N` for `twoState`, `N_on` for `myosim`). Land's `Ca_TRPN` keeps evolving (it no longer buffers; `Ta` stays available as a comparator) | 93 | the XB thin filament, including its bound-head feedback (`Pu = 1 − N − bound`) | closed |

Mechanics of the embedding: beats start at `CaFirstBeat + k·CaPeriod`; T-World gets `t` in
ms since the beat onset, so its 1 ms stimulus fires every beat; `evaluateModel` restarts the
integrator at stimulus on/off (`ca.beatKnots`). Before `CaFirstBeat` the block is **frozen** at
its pre-paced state, so beat 1 starts exactly from the standalone steady state. The vendored
files are untouched: the `'xb'` correction is applied to the returned derivative vector
(`ydot(8) += ydot(13) − J_xb; ydot(13) = J_xb`, verified `ydot(13) ≡ Bmax·ydot(71)`).
Per-state `AbsTol` (1e-6 for the T-World block, T-World's own default) is passed by
`evaluateModel`; the cross-bridge states keep theirs. The C MEX path is refused with any Ca
model, as before. Pre-pacing at another period: `CaTworld.prebeats`; T-World parameter
overrides (cell type, current multipliers, sex, stimulus): `CaTworld.param`.

## 3. Compatibility verdict

**Compatible, with two numerical caveats that are handled.**

- The Ca layer's design (a Ca source feeding a thin-filament gate on `ka_eff`, states appended
  last, beat knots) took the 93-state block without changes to the RHS.
- Units: ms/mM vs s/µM, converted in the wrapper. Scales: `[Ca]_i ≈ 1e-4 mM` is below the
  cross-bridge `AbsTol` 1e-4, hence the per-state `AbsTol`. `RelTol`: the harness uses 1e-3
  (T-World's default); `evaluateModel`'s 1e-2 default is loose for an action potential.
- Stiffness: the AP upstroke sets the step size for the whole system. Cost on this box
  (one worker, `human_twitch_t1_isoT`, ss = 61, 0.3 s rest + 3 beats, isometric):

| case | wall (s) | points |
|---|---|---|
| `signal`, human / marzban thin filament | 13.1 / 7.8 | 6616 |
| `land` | 33.5 / 17.3 | 6729 |
| `xb` | 35.1 / 22.9 | 6730 |

  i.e. ~2.5× the cost of the prescribed-transient run for the embedded block. Fine for twitch
  studies; a fit loop should use `'signal'` unless the feedback is the question.
- Correctness of the embedding: beat 1 of `'land'` reproduces the standalone T-World beat to
  **max |ΔCa| = 5e-4 µM** (different integrator/tolerances); `'signal'` matches `'land'` to
  2.4e-3 µM (table interpolation).

## 4. Both feedback cases, measured

Two thin-filament sets: **human** = the EHT-twitch fit of `human_twitch_t1_isoT`
(`tf_k_on` 9.22 /(µM s), `tf_k_off` 5.08 /s, `K_coop` 20) and **marzban** = the Marzban 2020
rat defaults (101, 724, 9.68). Last of 3 beats:

| thin filament | coupling | Ca peak (µM) | Ca TTP (ms) | F_dev peak (kPa) | F TTP (ms) | RT50 (ms) | gate max |
|---|---|---|---|---|---|---|---|
| human | signal / land | 0.425 | 53.5 | 10.1 / 10.0 | 145.5 | 105.5 | 0.145 |
| human | **xb** | **0.581** | **34** | **12.3** | 114.5 | 118 | 0.185 |
| marzban | signal / land | 0.425 | 53.5 | 0.32 | 91.5 | 144 | 0.006 |
| marzban | **xb** | **1.123** | 49.5 | 0.98 | 73 | 63.5 | 0.018 |

**Open loop (`signal`/`land`):** T-World's 0.42 µM transient opens only 15 % of the EHT-fit's
thin filament (gate max 0.145) and gives a **10 kPa** twitch, against 46 kPa with the de Lange
0.15 → 0.60 µM `risedecay` transient the fit was made with. The fitted thin filament is tuned to
that transient's level and 93 ms TTP; T-World is lower and faster (TTP 54 ms). Force TTP 146 ms
and RT50 106 ms are in the EHT range regardless.

**Closed loop (`xb`), human set:** the XB thin filament holds about the same Ca as Land's
troponin (25 vs 27 µM peak bound) but binds it **more slowly** (k_on 9.2 /(µM s) against Land's
effective k_off 78.5 /s with n_H 1.65 at 0.76 µM), so less Ca is buffered during the upstroke:
the transient peaks **earlier and 37 % higher** (0.58 µM at 34 ms), decays faster afterwards,
and the twitch grows 23 %. Permissive fraction 0.22 vs 0.18 open loop.

**Closed loop, marzban set:** the fast/weak thin filament stays <2 % permissive, so the 70 µM
TnC buffer effectively disappears and the Ca transient **more than doubles** (1.12 µM).

The last row is the thing to decide, not a bug: **in Land's model `Ca_TRPN` is at once the Ca
buffer and the activator; in this model `N` is a regulatory switch whose permissive fraction
need not equal the Ca-bound TnC fraction.** The `'xb'` mapping takes them as equal. If that is
not wanted, the alternatives are (a) keep Land's buffer and let only the gate come from the XB
thin filament (that is exactly `'land'`), or (b) add a separate stoichiometric TnC-Ca state to
the Ca layer and drive `N` from it. Which one fits the question is the user's call; both
existing couplings stay available.

## 5. What a user does

```matlab
P = loadParams('human_twitch_t1_isoT');
P.CaModel = 'twoState';  P.CaInput = 'tworld';
P.CaPeriod = 1;  P.CaFirstBeat = 0.3;
P.CaTworld = struct('coupling', 'xb');        % 'signal' | 'land' | 'xb'; prebeats, param, state, X0, absTol
P.odeRelTol = 1e-3;  P.Velocity = 0;
P = getParams(P, [], true, false);  P.Vums = 0;  P.v = 0;
[~, out] = evaluateModel(@dPUdT_CombinedTransitions, [0 3.3], P);
% out.Ca (uM), out.CaGate, out.CaState(:, 1) = N, out.CaState(:, 2:end) = the 93 T-World states
```

Nothing of `CaTworld` is written into snapshots (it is a struct); `CaInput = 'tworld'` in a
snapshot without a `CaTworld` field resolves to `'land'` from the stored 1 Hz endocardial state.

## 6. Fitting the EHT twitch with T-World's Ca (2026-10-14)

Tiers `tw1_isoT` (adult beat as granted, coupling `'signal'`) and `tw2_caH` (SERCA, ICaL, NCX
multipliers freed, pre-paced) in `Analyses/HumanTwitch/`; comparison in `CompareTwitchFits.m`,
[`results/twitch_fit_tw1_tw2.png`](results/twitch_fit_tw1_tw2.png),
[`results/twitch_fit_tw1_tw2.csv`](results/twitch_fit_tw1_tw2.csv). rms 0.97 % as granted,
0.75 % with the Ca handling freed (de Lange transient: 0.77 %); the identified net cycle factor
is 0.22–0.24 against 0.45 with de Lange's Ca. The closed-loop `tw1_isoT_xb` stalled at 6.7 %
for the §4 reason. Full account: `Docs/reference/tworld-ca-source.md` §7.

## 7. A linked TnC–Ca state: coupling `'xbtnc'` (2026-10-22)

Design, equations, detailed-balance argument and parameters:
[`tnc_state_proposal.md`](tnc_state_proposal.md). In short, a regulatory unit is blocked or
permissive × Ca-free or Ca-bound. `C` (Ca-bound TnC) is the buffer, and T-World's buffer flux
becomes `Bmax_TnClow·dC/dt`. Ca binds with Land's TnC kinetics. Ca-bound units switch on with
`k_sw` and Ca-free ones with `k_sw/λ`. Permissive units release Ca `λ^μ` times slower. The
existing bound-head holding (`Pu = 1 − N − bound`) is kept. μ = 1 is detailed balance, and μ = 0 is
exactly Land's buffer. Off by default: `CaTnC.use` / `CaTworld.coupling = 'xbtnc'`. `CaModel =
'none'`, `'twoState'` and the `'land'`/`'xb'` couplings stay **byte-identical** (`RhsFingerprint`:
PU0 and RHS on 5 configs, `isequal`). `TestTnCState` passes: edge fluxes 1e-14 at μ = 1, `dC` =
Land's `dCa_TRPN` to 1e-14 at μ = 0, and bound heads raise C only when μ = 1.

### 7.1 Twitch (the §4 table, rerun): `RunTnCCoupling.m`, [`results/tnc_coupling.csv`](results/tnc_coupling.csv), [`results/tnc_coupling_human.png`](results/tnc_coupling_human.png), [`results/tnc_coupling_marzban.png`](results/tnc_coupling_marzban.png)

Last of 3 beats, λ = 10 unless stated; TnC-Ca = T-World state 13.

| thin filament | case | Ca peak (µM) | Ca TTP (ms) | F_dev (kPa) | F TTP (ms) | RT50 (ms) | gate max | TnC-Ca dia → peak (µM) |
|---|---|---|---|---|---|---|---|---|
| human | land | 0.424 | 53.5 | 10.0 | 146 | 106 | 0.144 | 10.4 → 27.1 |
| human | xb | 0.581 | 34 | 12.3 | 114 | 119 | 0.185 | 10.4 → 25.2 |
| human | **xbtnc μ=1** | **0.409** | 43 | 14.0 | 171 | 149 | 0.211 | 10.5 → **30.0** |
| human | xbtnc μ=0 | 0.424 | 53.5 | 13.3 | 160 | 116 | 0.204 | 10.4 → 27.0 |
| human | xbtnc μ=1, λ=3 | 0.359 | 38.5 | 2.3 | 140 | 227 | **0.913** | 10.8 → 32.6 |
| marzban | land | 0.424 | 53.5 | 0.32 | 92 | 144 | 0.006 | 10.4 → 27.1 |
| marzban | xb | **1.126** | 49.5 | 0.98 | 73 | 64 | 0.018 | 10.4 → **11.8** |
| marzban | **xbtnc μ=1** | **0.422** | 53 | 0.33 | 103 | 136 | 0.007 | 10.5 → 27.2 |
| marzban | xbtnc μ=0 | 0.424 | 53.5 | 0.33 | 103 | 135 | 0.007 | 10.4 → 27.0 |

- **The defect is gone.** With the Marzban set the buffer is back to 27 µM, and the Ca transient
  is back to T-World's own (0.42 µM, TTP 53 ms instead of 1.13 µM). With the human set the
  transient is now *lower* than Land's (0.41 µM): permissive units hold Ca λ× tighter, so TnC
  takes up 30 instead of 27 µM. Beat-to-beat drift of the Ca peak is < 0.3 % (λ = 10).
- **μ = 0 reproduces Land's Ca exactly** (same buffer). Force still differs from `'land'`
  because the switch is driven by C rather than by free Ca.
- **The cost at μ = 1 is relaxation.** RT50 is 149 vs 106 ms with the human set: Ca leaves the
  permissive (held) units at koff/λ = 7.9 /s, so C, and with it the switch, decays slowly. This
  is the expected sign. Whether TnC Ca dissociation limits cardiac relaxation is the Davis &
  Tikunova argument, and it is a property to fit, not a bug.
- λ = 3 with the human set does not relax: the Ca-free leak `k_sw/λ` = 4.7 /s against `k_off` 5.1 /s
  leaves 87 % of units permissive in diastole. λ is bounded below by relaxation (proposal §4).

### 7.2 Steady-state force–pCa at SL 1.9 vs 2.2 µm: `RunTnCForcePCa.m`, [`results/tnc_lda.csv`](results/tnc_lda.csv), [`results/tnc_force_pca.png`](results/tnc_force_pca.png)

Active force = F − F(pCa 9), Hill fit per SL. All 432 points are steady (relative drift < 1e-7
over the last 0.5 s of 4 s).

| thin filament | variant | pCa50 1.9 → 2.2 | **ΔpCa50** | Fmax 1.9 / 2.2 (kPa) |
|---|---|---|---|---|
| human | twoState (existing) | 6.356 → 6.465 | **0.109** | 44.8 / 63.6 |
| human | TnC μ=1 λ=10 | 6.490 → 6.571 | 0.081 | 43.1 / 60.7 |
| human | TnC μ=1 λ=30 | 6.401 → 6.484 | 0.083 | 44.1 / 62.5 |
| human | TnC μ=0 λ=10 | 6.341 → 6.427 | 0.086 | 43.3 / 60.9 |
| marzban | twoState (existing) | 5.279 → 5.353 | **0.074** | 43.9 / 62.9 |
| marzban | TnC μ=1 λ=10 (default k_sw) | 6.047 → 6.029 | −0.018 | 1.4 / 3.1 ✗ |
| marzban | TnC μ=1 λ=10, k_sw = k_on·25 µM | 6.607 → 6.710 | **0.103** | 40.9 / 55.4 |
| marzban | TnC μ=0 λ=10, k_sw = k_on·25 µM | 6.273 → 6.352 | 0.079 | 41.1 / 55.6 |

(The human set with `k_sw = k_on·25 µM` is permissive at pCa 9, so it has no Ca regulation and is
not shown. See the csv.)

**Emergent length-dependent TnC Ca binding** (μ = 1). At the same free Ca, C rises from SL 1.9 to
2.2 by +50 % (human, pCa 6.6), +36 % (human λ = 30, pCa 6.4) and +25 % (Marzban, pCa 6.6–7.0). It
vanishes at saturation (pCa 5) and is exactly 0 at μ = 0. This is the Hofmann & Fuchs 1987
observation (more Ca on cardiac TnC at long length, dependent on XB attachment), and it comes out
with no length parameter. It is also the mechanism behind Allen & Kentish's length-dependent
myoplasmic Ca.

### 7.3 What this answers

1. **LDA is already in the model without any β₁, and it does not come from TnC.** The existing
   twoState gives ΔpCa50 = 0.11 (human) / 0.07 (Marzban). That lies at the low end of the
   0.1–0.2 literature range. It comes entirely from the length dependence of bound heads (overlap
   + thick-filament recruitment) acting through "bound heads hold units on". This supports the
   user's doubt: Land's explicit `β₁·(λ − 1)` ca50 shift is redundant here, because the XB model
   carries its own length signal into the thin filament.
2. **The thermodynamic TnC linkage adds at most ~0.02–0.03 pCa units.** Compare the Marzban
   rescaled set at μ = 1 vs μ = 0 (0.103 vs 0.079): the linkage adds +0.024. With the human set
   it adds nothing (0.081 vs 0.086). Driving the switch through a saturating C instead of linear
   Ca costs about 0.02–0.03 of the existing LDA. Net, the TnC state leaves LDA where it was. It
   makes the *buffer* length- and force-dependent, and that is what the closed loop needed.
3. **Recommendation for the closed loop:** use `'xbtnc'` with μ = 1, not `'xb'`. It is the only
   coupling where both the Ca transient (buffer) and the activation (switch) are right by
   construction for any thin-filament set, and where the force→Ca feedback has the
   experimentally observed sign. Any production use must refit `k_sw` (and λ, which is bounded
   below by relaxation) together with the `tf_*` set. The default `k_sw` mapping fails for
   Marzban. The tw1_isoT_xb refit (6.7 % rms) is the natural first test. It was not run here, and
   no defaults or snapshots were changed.

### 7.4 Using it

```matlab
P = loadParams('human_twitch_t1_isoT');
P.CaModel = 'twoState';  P.CaInput = 'tworld';  P.CaPeriod = 1;  P.CaFirstBeat = 0.3;
P.CaTworld = struct('coupling', 'xbtnc');
P.CaTnC = struct('lambda', 10, 'mu', 1);          % Marzban set: add 'k_sw', tf_k_on*25
P.odeRelTol = 1e-3;  P.Velocity = 0;
P = getParams(P, [], true, false);  P.Vums = 0;  P.v = 0;
[~, out] = evaluateModel(@dPUdT_CombinedTransitions, [0 3.3], P);
% out.CaState(:, 1:3) = [N C Q]; out.CaState(:, 4:end) = T-World; Ca on TnC = 70 uM * C
```

Without T-World, `P.CaTnC.use = true` gives the same thin filament with any Ca input
(`RunTnCForcePCa.m`). `getParams` warns once per set when it cannot regulate:
`getParams:CaTnCLeak` (permissive at pCa 9, so raise λ) and `getParams:CaTnCCap` (cannot
activate at pCa 4.5, so raise `k_sw`). The check classifies every set run here correctly:
human λ = 3 and human `k_sw` = k_on·25 µM leak, Marzban with the default `k_sw` is capped, and
human default and Marzban `k_sw` = k_on·25 µM pass.
