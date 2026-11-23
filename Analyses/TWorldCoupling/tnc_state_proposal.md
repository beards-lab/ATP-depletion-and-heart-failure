# A linked TnC–Ca state for the closed-loop T-World ↔ XB coupling

**Status:** design + prototype, 2026-10-22. Off by default. Switch: `params.CaTnC.use = true`
(any Ca input, `CaModel = 'twoState'` only) or `params.CaTworld.coupling = 'xbtnc'` (turns it on).
Code: `Model/calciumActivation.m` (`linkedTnC`), `Model/getParams.m` (`buildTnC`),
`Model/tworldCaLayer.m`. Checks: `TestTnCState.m`; byte-identity: `RhsFingerprint.m`.
Results: `conclusions.md` §7.

## 1. The defect

Coupling `'xb'` sets T-World's troponin buffer flux to `Bmax_TnClow · dA/dt`, where `A = 1 − N` is
the **permissive** fraction of the XB thin filament. That makes "Ca bound to TnC" and "regulatory
unit on" the same thing. They are not: in Land 2017 (and in T-World) `Ca_TRPN` is ≈0.15 at
diastole and ≈0.38 at peak, while only a few % of units are permissive with the Marzban set.
With the Marzban set, then, the 70 µM buffer disappears and the Ca transient doubles (§4 of
`conclusions.md`).

## 2. Proposal: one regulatory unit, two binary coordinates

Each regulatory unit (one TnC low-affinity site plus its tropomyosin stretch) is
blocked (B) or permissive (P), and its TnC site is Ca-free (0) or Ca-bound (1):

```
            kb(Ca)                          kb(Ca)
   B0  <=============>  B1          P0  <=============>  P1
          koff                            koff / λ^μ

   B1 --k_sw·c_on-->  P1             B0 --(k_sw/λ)·c_on-->  P0
   P1 --k_off·c_off·f_u--> B1        P0 --k_off·c_off·f_u--> B0
```

- `kb(Ca) = koff·(Ca/ca50)^n`: Land's TnC on-rate. It is the same in both regulatory states.
- `c_on = 1 + K_coop(1 − N)` and `c_off = 1 + K_coop·N` are the existing twoState
  nearest-neighbour cooperativity (mean field). `f_u = P_u/(1 − N)`, with `P_u = 1 − N − bound`,
  is the fraction of permissive units with no head bound. As in twoState, a unit held by a bound
  head cannot switch off. That rule is the XB feedback.
- Mean-field states (3, replacing twoState's 1): `N = B0 + B1`, `C = B1 + P1` (the buffer), and
  `Q = P1`.

```
dC/dt = kb·(B0 + P0) − koff·B1 − (koff/λ^μ)·P1
dQ/dt = kb·P0 − (koff/λ^μ)·P1 + k_sw·c_on·B1 − k_off·c_off·f_u·P1
dN/dt = −[k_sw·c_on·B1 − k_off·c_off·f_u·P1] − [(k_sw/λ)·c_on·B0 − k_off·c_off·f_u·P0]
J_buf = Bmax_TnClow · dC/dt    (replaces Land's flux in T-World's Ca balance, coupling 'xbtnc')
gate  = P_u/(1 − bound)        (unchanged)
```

### Detailed balance

Around the square B0 → B1 → P1 → P0 → B0, the product of forward rate constants over reverse
rate constants is

  [kb/koff] · [k_sw c_on / (k_off c_off f_u)] · [(koff/λ^μ)/kb] · [k_off c_off f_u / ((k_sw/λ) c_on)] = λ^(1−μ).

So the cycle carries no flux at equilibrium iff **μ = 1**. This holds for any values of the
cooperativity and head-holding factors, because each factor enters both switch edges. One
consequence follows directly: **a Ca switch is only possible if the switched state binds Ca more
tightly by the same factor.** The regulatory gain λ, which makes Ca-bound units switch on λ×
more easily than Ca-free ones, is also the TnC affinity gain of permissive over blocked units.
At λ = 1 there is no Ca regulation at all. This is the classical linkage argument for the Ca
switch: with heads as a third ligand it is the Hill/Eisenberg/Greene picture, and the Ca-affinity
gain from strong binding was measured by Güth & Potter 1987 and Pan & Solaro 1987.

With μ = 1, length- and XB-dependent buffering **emerges** without extra parameters. More bound
heads at long SL hold more units permissive. Permissive TnC holds Ca λ× tighter, so more Ca sits
on TnC at the same free Ca. The higher C in turn switches more units on, a positive loop. No
`β₁·(λ − 1)` shift of ca50 is involved.

### Land limit

μ = 0 makes `dC/dt = kb·(1 − C) − koff·C`, which is exactly Land's `dCa_TRPN`. C is then Land's
buffer for any switch state (checked to 1e-14, `TestTnCState` U3). The switch is still driven by C,
as Land drives TmBlocked by Ca_TRPN. This limit breaks detailed balance: at steady state a cycle
flux of 12 /s turns around the square at pCa 6.1 (U2/U3). Land's model has the same property
(Ca_TRPN has no back-action from TmBlocked). μ is therefore an interpolation knob between
"Land-like, non-equilibrium" (0) and "thermodynamically linked" (1).

## 3. Parameters

| symbol | default | meaning | source |
|---|---|---|---|
| `ca50` | 0.7645 µM | TnC Ca50 of the blocked state (Land's buffer at μ = 0) | Land 2017 intact mode, as in T-World `getContractionLand` |
| `n` | 1.65 | TnC Hill coefficient | Land 2017 / T-World |
| `koff` | 78.54 /s | TnC Ca off-rate, blocked units | Land 2017 / T-World (0.07854 /ms) |
| `λ` | 10 | linkage gain: switch-equilibrium gain of Ca-bound units = TnC affinity gain of permissive units (μ = 1) | order of magnitude of the strong-XB/rigor gain in TnC Ca affinity (Güth & Potter 1987 J Biol Chem; Pan & Solaro 1987 J Biol Chem; Hofmann & Fuchs 1987 Am J Physiol 253:C90 and C541). The fold value is **not** pinned from those papers here. Treat it as a free parameter, constrained below by relaxation (λ must suppress the Ca-free switch-on leak `k_sw/λ`). |
| `μ` | 1 | fraction of the linkage free energy expressed on TnC (1 = detailed balance, 0 = Land buffer) | design choice |
| `k_sw` | 2·tf_k_on·ca50 | Ca-bound switch-on rate (1/s); matches twoState's `k_on·Ca` at Ca = ca50 for half-saturated TnC | mapping, see §4. **It does not fit the Marzban set.** |
| `Bmax_TnClow` | 70 µM | TnC low-affinity sites | T-World buffering block |

Evidence that heads feed back on TnC:

- Allen & Kentish 1988, J Physiol 407:489: in ferret ventricle, shortening raises myoplasmic Ca
  for as long as the muscle stays short, and re-stretch reverses it. Ca comes off TnC when force
  drops.
- Housmans, Lee & Blinks 1983: an extra aequorin light signal after a quick release.
- Hofmann & Fuchs 1987 (Am J Physiol 253:C90): Ca bound to cardiac TnC rises with length, and this
  depends on XB attachment. Their companion paper (C541) reports a force-dependent component of
  TnC Ca binding.
- Literature LDA for the 1.9 → 2.2–2.3 µm step is about 0.1–0.2 pCa units (rat/ferret/human
  skinned myocardium).

## 4. Known limits of the prototype

- **`k_sw` mapping.** The twoState on-rate `k_on·Ca` grows without bound in Ca. The new one,
  `k_sw·C`, saturates at TnC saturation. The default `k_sw = 2·k_on·ca50` works for the human set,
  but it caps the Marzban set at 155 /s against `k_off` 724 /s, so Fmax collapses to 1.4–3 kPa
  (§7.3). With `k_sw = k_on·25 µM` Fmax is restored. Any production use needs `k_sw` (and λ)
  refitted together with `tf_*`.
- **Relaxation constraint.** λ must make the Ca-free leak small compared with the switch-off rate:
  `k_sw/λ ≪ k_off·(1 + K_coop)`. With the human set (`k_off` 5.1 /s), λ = 3 at the default k_sw
  leaves 87 % of units permissive in diastole. λ = 10 at `k_sw = k_on·25 µM` leaves 99 %.
- Mean field: heads are distributed over permissive units in proportion (`f_u`), whether or not
  their TnC holds Ca.
- The T-World diastolic TnC state (`buffers_TnClow`, state 13) is bookkeeping only. It starts at
  Land's value, and its derivative becomes `Bmax·dC/dt`.
