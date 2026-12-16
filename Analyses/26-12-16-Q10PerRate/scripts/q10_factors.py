"""Factor from the rig temperature to 37 C implied by each published Q10 (issue #132).
Run: python q10_factors.py   -> prints the table, writes ../figures/q10_per_rate.png
Every Q10 below is copied from the source named in the row; see report.md for where it was read."""
import os, sys
sys.stdout.reconfigure(encoding="utf-8")
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

T_RIG, T_BODY = 22.0, 37.0          # rig: room temperature, 20-25 C carried as the range (#43)
f = lambda q, t0=T_RIG: q ** ((T_BODY - t0) / 10.0)

# (group, label, Q10 low, Q10 high, source key)
A, B, M = "Tewari 2016, mouse strips 17 and 37 °C (fitted)", \
          "Tewari 2016 heart-failure model, rat twitches 37.5 °C (fitted)", \
          "measured, other laboratories"
rows = [
 ("Whole-muscle observables", "k_tr and ATPase, rat skinned, 15–25 °C", 3.5, 3.5, M),
 ("Whole-muscle observables", "k_tr, human intact, 27–37 °C", 2.8, 2.8, M),
 ("Whole-muscle observables", "tension cost, rat skinned", 2.5, 2.5, M),
 ("Whole-muscle observables", "maximum tension, rat / bovine skinned", 1.3, 1.4, M),
 ("Whole-muscle observables", "unloaded shortening, rat intact, 18–33 °C", 4.6, 4.6, M),
 ("Attachment and weak-to-strong", "k_a, k_1 (Tewari, mouse)", 1.44, 1.44, A),
 ("Attachment and weak-to-strong", "k_a, k_1 (Tewari, rat)", 3.82, 3.82, B),
 ("Attachment and weak-to-strong", "force-generation step, rabbit soleus and psoas", 6.7, 6.8, M),
 ("Reverse steps", "k_d, k_-1 (Tewari, mouse)", 1.44, 1.44, A),
 ("Reverse steps", "k_d, k_-1 (Tewari, rat)", 2.39, 2.39, B),
 ("Reverse steps", "reversal of force generation, soleus / psoas", 1.6, 2.5, M),
 ("Ratchet and detachment", "k_2 ratchet (Tewari, mouse)", 3.03, 3.03, A),
 ("Ratchet and detachment", "k_3 detachment (Tewari, mouse)", 1.44, 1.44, A),
 ("Ratchet and detachment", "k_2, k_3 (Tewari, rat)", 6.73, 6.73, B),
 ("Ratchet and detachment", "detachment step, soleus / psoas", 2.6, 4.0, M),
 ("Ratchet and detachment", "delayed-tension rate 2πb, bovine myocardium", 3.8, 3.8, M),
 ("Ratchet and detachment", "quick-recovery rate 2πc, bovine: ≥30 °C to ≤25 °C", 2.7, 5.5, M),
 ("Thin filament", "Ca on / off troponin, N–P switch (Rice constants)", 1.3, 1.6, B),
 ("Passive", "dashpot and its series spring (Tewari, mouse)", 1.07, 1.07, A),
]
col = {A: "#257de0", B: "#f47230", M: "#00b894"}
mk = {A: "o", B: "s", M: "D"}

print(f"{'row':58s} {'Q10':>11s} {'x from 20':>12s} {'x from 22':>12s} {'x from 25':>12s}")
for g, lab, lo, hi, s in rows:
    q = f"{lo:g}" if lo == hi else f"{lo:g}-{hi:g}"
    rng = lambda t: f"{f(lo,t):.1f}" if lo == hi else f"{f(lo,t):.1f}-{f(hi,t):.1f}"
    print(f"{lab:58s} {q:>11s} {rng(20):>12s} {rng(22):>12s} {rng(25):>12s}")
print(f"uniform factor used in the host-kinetics report: Q10 3.5 -> x{f(3.5):.2f} from 22 C")

fig, ax = plt.subplots(figsize=(9.2, 8.0), dpi=160)
y, yt, yl, seen, last = 0, [], [], set(), None
for g, lab, lo, hi, s in rows:
    if g != last:
        y -= 0.9
        ax.text(0.92, y, g, fontsize=10, fontweight="bold", color="#191919", ha="left", va="center")
        y -= 1; last = g
    if lo != hi:
        ax.plot([f(lo), f(hi)], [y, y], color=col[s], lw=2, solid_capstyle="round", zorder=2)
        ax.plot([f(lo), f(hi)], [y, y], mk[s], color=col[s], ms=7, mec="white", mew=1.2, zorder=3,
                label=None if s in seen else s)
    else:
        ax.plot(f(lo), y, mk[s], color=col[s], ms=8, mec="white", mew=1.2, zorder=3,
                label=None if s in seen else s)
    seen.add(s)
    q = f"{lo:g}" if lo == hi else f"{lo:g}–{hi:g}"
    ax.text(f(hi) * 1.09, y, f"Q10 {q}", fontsize=8, color="#666666", va="center", zorder=4,
            bbox=dict(fc="white", ec="none", pad=1.2))
    yt.append(y); yl.append(lab); y -= 1
ax.axvline(f(3.5), color="#191919", lw=1, ls=(0, (4, 3)), zorder=1)
ax.text(f(3.5) * 1.03, 0.1, "uniform ×6.5 (Q10 3.5)\nused for every rate", fontsize=8.5, color="#191919", va="top")
ax.set_xscale("log"); ax.set_xlim(0.9, 34); ax.set_ylim(y + 0.3, 0.4)
ax.set_xticks([1, 2, 3, 5, 10, 20]); ax.set_xticklabels(["×1", "×2", "×3", "×5", "×10", "×20"])
ax.set_yticks(yt); ax.set_yticklabels(yl, fontsize=8.5, color="#191919")
ax.set_xlabel("Rate factor from 22 °C to 37 °C implied by the published Q10", fontsize=9.5, color="#191919")
ax.grid(axis="x", color="#e6e6e6", lw=0.8); ax.set_axisbelow(True)
for sp in ("top", "right", "left"): ax.spines[sp].set_visible(False)
ax.spines["bottom"].set_color("#bbbbbb"); ax.tick_params(axis="y", length=0); ax.tick_params(axis="x", colors="#666666")
ax.legend(loc="upper left", bbox_to_anchor=(-0.02, -0.07), fontsize=8.5, frameon=False)
ax.set_title("One Q10 does not fit every step of the cross-bridge cycle", fontsize=12, loc="left", color="#191919")
fig.tight_layout()
out = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "figures", "q10_per_rate.png")
fig.savefig(out); print("wrote", os.path.normpath(out))
