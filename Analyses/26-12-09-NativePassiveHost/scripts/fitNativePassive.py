"""fitNativePassive.py -- the measured relaxed static passive in the model's own passive slot (#83).

Fits  sigma = k * max(SL - Lsc0, 0)^gamma  (Model/dPUdT_CombinedTransitions.m, the UsePassive branch)
to the quasi-static passive of seven skinned mouse trabeculae: relaxed, PNB + Mava, 100 s ramp from
0.95 to 1.1757 Lo. Loading, baseline (slack hold at 0.8 Lo) and the per-preparation SL(L) map are those
of Analyses/TriSegCaPlan/passiveBackground.py (#82), repeated here so this folder runs on its own.

Two fits:
  mean     one law through the mean curve of the seven preparations (the native static law)
  shared   Lsc0 and gamma shared, one amplitude k per preparation (the between-preparation spread)

    python -I fitNativePassive.py [data root]     data root default: <repo>/data, else the main checkout's
Writes results/native_fit.json, results/native_curves.csv, figures/native_static_law.png
"""
import glob, json, os, sys
import numpy as np
from scipy.ndimage import median_filter, uniform_filter1d
from scipy.optimize import least_squares
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt

HERE = os.path.dirname(os.path.abspath(__file__)); AN = os.path.dirname(HERE); ROOT = os.path.dirname(os.path.dirname(AN))
cands = [sys.argv[1]] if len(sys.argv) > 1 else [os.path.join(ROOT, 'data'), r'C:\home\git\ATP-depletion-and-heart-failure\data']
DATA = next(os.path.join(c, 'PassiveCaSrc2') for c in cands if os.path.isdir(os.path.join(c, 'PassiveCaSrc2')))
DATES = ['20240705', '20241010', '20241121', '20241212', '20241217', '20241219', '20241220']
PAT = '*100s_Relax_PNB_Mava.txt'
INCUMBENT = (11297.1, 1.80093, 7.68907)     # robust1_seed k_pas, Lsc0, gamma
HOST = (6.67, 1.51, 7.0)                    # P21 host, k_passive (50 mmHg), Lsc0, gamma


def law(p, s): return p[0] * np.maximum(np.asarray(s, float) - p[1], 0) ** p[2]


def load(dd):
    g = [x for x in glob.glob(f'{DATA}/{dd}/{PAT}') if '10C' not in x]
    return np.loadtxt(g[0], skiprows=4)


def ramp(d):
    """the rising ramp: time, laser SL (median filtered), stress above the slack baseline, L"""
    L = d[:, 1]; t = d[:, 0]; hi = np.where(L > 1.1)[0]; i2 = hi[-1]
    lo = np.where(L[i2:] < 0.85)[0] + i2; j1 = lo[0]
    ris = np.where(L[j1:] > 0.85)[0]; j2 = j1 + (ris[0] if len(ris) else len(L) - j1 - 1)
    b = np.median(d[(t > t[j1] + 5) & (t < t[j2] - 1), 2])
    r0 = np.where(L > L[0] + 0.003)[0][0]; r1 = np.where(L > L[i2] - 0.003)[0][0]
    return median_filter(d[:, 3], size=401)[r0:r1], uniform_filter1d(d[:, 2] - b, 100)[r0:r1], L[r0:r1]


def curve(sl, f, bin=0.02):
    ok = (sl < 2.45) & (sl > 1.9); sl, f = sl[ok], f[ok]
    e = np.arange(sl.min(), sl.max() + bin, bin); c = []; v = []
    for a in range(len(e) - 1):
        m = (sl >= e[a]) & (sl < e[a + 1])
        if m.sum() > 5: c.append(np.median(sl[m])); v.append(np.median(f[m]))
    return np.maximum.accumulate(np.array(c)), np.array(v)


raw = {dd: ramp(load(dd)) for dd in DATES}
slmap = {dd: (np.polyfit(r[2], r[0], 2) if np.median(r[0]) > 1.5 else None) for dd, r in raw.items()}
Lg = np.linspace(0.95, 1.1757, 50)
pool = np.polyfit(Lg, np.mean([np.polyval(p, Lg) for p in slmap.values() if p is not None], 0), 2)
cur = {}
for dd, (sl, f, L) in raw.items():
    cur[dd] = curve(np.polyval(slmap[dd] if slmap[dd] is not None else pool, L), f)

lo = max(c[0] for c, v in cur.values()); hi = min(c[-1] for c, v in cur.values())
grid = np.linspace(lo, hi, 40)                      # the range all seven preparations cover
Y = np.array([np.interp(grid, c, v) for c, v in cur.values()]); mean = Y.mean(0)

# --- fit 1: one law through the mean curve. k is fitted as log; Lsc0 bounded below the data.
unp = lambda q: (np.exp(q[0]), q[1], q[2])
f1 = least_squares(lambda q: law(unp(q), grid) - mean, [np.log(50.), 1.6, 5.], bounds=([-5, 1.0, 1.5], [15, lo - 0.01, 12]))
pfree = unp(f1.x); rms_free = float(np.sqrt(np.mean(f1.fun ** 2)))
# how sloppy: best rms with Lsc0 pinned on a ladder
ladder = []
for L0 in [1.3, 1.4, 1.51, 1.6, 1.7, 1.8]:
    f = least_squares(lambda q: law((np.exp(q[0]), L0, q[1]), grid) - mean, [np.log(50.), 5.], bounds=([-5, 1.5], [15, 14]))
    ladder.append(dict(Lsc0=L0, k=float(np.exp(f.x[0])), gamma=float(f.x[1]), rms=float(np.sqrt(np.mean(f.fun ** 2)))))
# Lsc0 is not identifiable on 1.97-2.23 um (the free fit runs to its bound and the ladder's rms is flat
# against the 0.24 kPa scatter between preparations), so it is PINNED at 1.51 um, the host's value and
# the one in the model's own comment. The other rungs are carried as a sensitivity check downstream.
PIN = 1.51
lp = next(l for l in ladder if l['Lsc0'] == PIN); pm = (lp['k'], PIN, lp['gamma']); rms_mean = lp['rms']
# --- fit 2: shared shape, one amplitude per preparation (each on its own measured range)
def res2(q):
    r = []
    for i, (c, v) in enumerate(cur.values()):
        r.append(law((np.exp(q[2 + i]), q[0], q[1]), c) - v)
    return np.concatenate(r)
f2 = least_squares(lambda q: res2(np.concatenate([[PIN], q])), [pm[2]] + [np.log(pm[0])] * 7, bounds=([1.5] + [-5] * 7, [12] + [15] * 7))
f2.x = np.concatenate([[PIN], f2.x]); kprep = np.exp(f2.x[2:]); amp = {dd: float(k / np.exp(np.mean(np.log(kprep)))) for dd, k in zip(DATES, kprep)}

SLT = [2.0, 2.1, 2.2, 2.3]
tab = {}
for x in SLT:
    meas = [float(np.interp(x, c, v)) for c, v in cur.values() if c[0] - 0.01 <= x <= c[-1] + 0.005]
    tab[str(x)] = dict(law=float(law(pm, x)), n=len(meas), mean=float(np.mean(meas)) if meas else None,
                       min=float(np.min(meas)) if meas else None, max=float(np.max(meas)) if meas else None,
                       incumbent=float(law(INCUMBENT, x)), host=float(law(HOST, x)))
out = dict(law=dict(k=pm[0], Lsc0=pm[1], gamma=pm[2]), rms_mean_kPa=rms_mean, free_fit=dict(k=pfree[0], Lsc0=pfree[1], gamma=pfree[2], rms=rms_free, note='Lsc0 at its lower bound'), fit_range_um=[float(lo), float(hi)],
           data_range_um=[float(min(c[0] for c, v in cur.values())), float(max(c[-1] for c, v in cur.values()))],
           per_prep_range_um={dd: [float(c[0]), float(c[-1])] for dd, (c, v) in cur.items()},
           Lsc0_ladder=ladder, shared=dict(Lsc0=float(f2.x[0]), gamma=float(f2.x[1]), amplitude_rel_geomean=amp,
                                           rms_kPa=float(np.sqrt(np.mean(f2.fun ** 2)))), table=tab)
os.makedirs(os.path.join(AN, 'results'), exist_ok=True)
json.dump(out, open(os.path.join(AN, 'results', 'native_fit.json'), 'w'), indent=1)
np.savetxt(os.path.join(AN, 'results', 'native_curves.csv'), np.column_stack([grid, mean, law(pm, grid), Y.T]), delimiter=',',
           header='SL_um,mean_kPa,law_kPa,' + ','.join(DATES), comments='')

fig, ax = plt.subplots(1, 2, figsize=(11, 4.4)); sx = np.linspace(1.6, 2.35, 200)
for a in ax:
    for i, (dd, (c, v)) in enumerate(cur.items()): a.plot(c, v, color='0.6', lw=1, label='7 preparations, relaxed' if i == 0 else None)
    a.plot(grid, mean, 'k-', lw=2, label='mean of 7')
    a.plot(sx, law(pm, sx), 'C3-', lw=2, label='native static law: %.3g·(SL − %.2f)^%.2f' % pm)
    a.plot(sx, law((ladder[0]['k'], 1.3, ladder[0]['gamma']), sx), 'C3:', lw=1, label='same fit with the zero-stress length at 1.3 and 1.8 µm')
    a.plot(sx, law((ladder[-1]['k'], 1.8, ladder[-1]['gamma']), sx), 'C3:', lw=1)
    a.plot(sx, law(INCUMBENT, sx), 'C0--', label='incumbent law (high-Ca, fast)')
    a.plot(sx, law(HOST, sx), 'C2--', label='host law, on the host\'s length scale')
    a.axvspan(lo, hi, color='C3', alpha=0.07); a.set_xlabel('sarcomere length (µm)')
ax[0].set(ylabel='passive stress (kPa)', ylim=(-0.3, 12), xlim=(1.6, 2.35), title='The fitted law sits on the mean of the measured curves')
ax[0].legend(fontsize=7, loc='upper left')
ax[1].set(yscale='log', ylim=(0.01, 30), xlim=(1.6, 2.35), title='Below 1.97 µm the law is extrapolated (shaded: fitted)')
plt.tight_layout(); plt.savefig(os.path.join(AN, 'figures', 'native_static_law.png'), dpi=120)

print('native static law (Lsc0 pinned): k = %.5g kPa, Lsc0 = %.4f um, gamma = %.4f; rms %.3f kPa on %.2f-%.2f um' % (pm + (rms_mean, lo, hi)))
print('free fit: k = %.5g, Lsc0 = %.3f (bound), gamma = %.3f, rms %.3f' % (pfree + (rms_free,)))
print('preparations inside the law x their amplitude range: data range %.2f-%.2f um' % tuple(out['data_range_um']))
print('Lsc0 ladder (pinned Lsc0 -> k, gamma, rms):'); [print('   %.2f  %10.4g  %6.2f  %.3f' % (l['Lsc0'], l['k'], l['gamma'], l['rms'])) for l in ladder]
print('shared shape: Lsc0 %.3f gamma %.2f rms %.3f; amplitudes rel. geometric mean: %s' % (f2.x[0], f2.x[1], out['shared']['rms_kPa'], ', '.join('%.2f' % a for a in amp.values())))
for x in SLT: print('SL %.1f: law %.2f | measured mean %s (n=%d, %s-%s) | incumbent %.2f | host %.2f' % (x, tab[str(x)]['law'], tab[str(x)]['mean'], tab[str(x)]['n'], tab[str(x)]['min'], tab[str(x)]['max'], tab[str(x)]['incumbent'], tab[str(x)]['host']))
