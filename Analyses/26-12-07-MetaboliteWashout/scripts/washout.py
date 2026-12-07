"""Metabolite washout between contractions (issue #124).

Part 1: diffusion in an elliptical cross-section (axes W and T), (a) with the bath concentration
        held at the surface (stirred bath, the fast limit) and (b) in a bath that does not move at
        all (stagnant bath, the slow limit; this is the case of the unstirred microbaths).
Part 2: force rise (bath -> activating) and force fall (activating -> relaxing) from the
        per-contraction log files, as measured equilibration times.

Run from anywhere:  python washout.py [data_root]
data_root defaults to <main checkout>/data (data/ is git-ignored and lives in the main checkout).
Writes results/*.csv and figures/*.png next to this folder.
"""
import os, re, sys, glob, csv, subprocess
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from scipy.optimize import curve_fit
from scipy.integrate import solve_ivp
import scipy.sparse as sp_

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(HERE, "..", "results")
FIG = os.path.join(HERE, "..", "figures")
os.makedirs(OUT, exist_ok=True); os.makedirs(FIG, exist_ok=True)


def data_root():
    if len(sys.argv) > 1:
        return sys.argv[1]
    local = os.path.join(HERE, "..", "..", "..", "data")
    if os.path.exists(os.path.join(local, "11 19 2026 M", "dimensions.md")):
        return local
    common = subprocess.check_output(["git", "rev-parse", "--git-common-dir"], cwd=HERE, text=True).strip()
    return os.path.join(os.path.dirname(os.path.abspath(os.path.join(HERE, common)) if not os.path.isabs(common) else common), "data")


DATA = data_root()

PREPS = [("03/27", "03 27 2026 M"), ("04/03", "04 03 2026 F"),
         ("04/10", "04 10 2026 Male 2-8"), ("11/19", "11 19 2026 M")]

# Diffusion coefficients in the myofilament lattice, um^2/s: (low, central, high).
# Central values and their sources are discussed in the report; the range is what enters the answer.
D = {
    "Pi":            (200.0, 300.0, 600.0),
    "CrP":           (150.0, 260.0, 350.0),
    "ATP":           (100.0, 150.0, 250.0),
    "Ca via EGTA":   (100.0, 200.0, 400.0),   # Ca carried by EGTA / CaEGTA exchange
    "Ca, no buffer": (7.0, 14.0, 30.0),       # free Ca slowed by binding (contrast only)
}
REST_MIN = (1, 3, 5)
D_BATH_PI = 800.0      # Pi in free solution, um^2/s (H2PO4- 880, HPO4-- 760 at 25 C)
T_ACT = 14.0           # s in activating solution (13.7-14.9 s in the logs)
T_PRE = 60.0           # s in pre-activating solution before the next activation (from the logs)


def read_dims(folder):
    txt = open(os.path.join(DATA, folder, "dimensions.md"), encoding="utf-8").read()
    g = lambda k: float(re.search(r"\|\s*%s[^|]*\|\s*([\d.]+)" % k, txt).group(1))
    return g("Length"), g("Width"), g("Thickness")


class Ellipse:
    """Diffusion in an elliptical cross-section with axes W and T (semi-axes W/2, T/2), bath
    concentration held at the surface. One quadrant on a cell-centred grid (mirror symmetry on
    both axes); the curved boundary enters through the fractional distance to it, which keeps the
    matrix symmetric. All modes come from one dense eigen-decomposition, so every time course
    below is exact for the grid. mu are the eigenvalues of -Laplacian in 1/um^2; rate = D * mu."""
    def __init__(self, W, T, n=64):
        a, b = W / 2.0, T / 2.0
        hx, hy = a / n, b / n
        xs = (np.arange(n) + 0.5) / n                   # normalised cell centres
        X, Y = np.meshgrid(xs, xs, indexing="ij")
        inside = X ** 2 + Y ** 2 < 1.0
        num = -np.ones((n, n), int); num[inside] = np.arange(inside.sum())
        N = inside.sum(); A = np.zeros((N, N))
        for i in range(n):
            for j in range(n):
                if not inside[i, j]: continue
                p = num[i, j]
                for (di, dj, h, edge, c) in ((1, 0, hx, np.sqrt(1 - Y[i, j] ** 2), X[i, j]), (-1, 0, hx, None, None),
                                             (0, 1, hy, np.sqrt(1 - X[i, j] ** 2), Y[i, j]), (0, -1, hy, None, None)):
                    ii, jj = i + di, j + dj
                    if ii < 0 or jj < 0:                # symmetry axis: no flux
                        continue
                    if ii < n and jj < n and inside[ii, jj]:
                        A[p, p] += 1 / h ** 2; A[p, num[ii, jj]] -= 1 / h ** 2
                    else:                               # surface at a fraction theta of a cell
                        theta = max((edge - c) * n, 0.05)
                        A[p, p] += 1 / (theta * h ** 2)
        mu, V = np.linalg.eigh(A)
        self.mu, ones = mu, np.ones(N)
        proj = V.T @ ones                               # projection of a uniform 1
        self.mean_v = proj / N                          # mean of each mode
        self.cen_v = V[num[0, 0], :]                    # value of each mode at the centre
        self.c_uniform = proj
        self.c_production = proj / mu                   # steady profile for production q/D = 1
        self.mu1 = mu[0]


_geo = {}
def geo(W, T):
    if (W, T) not in _geo: _geo[(W, T)] = Ellipse(W, T)
    return _geo[(W, T)]


def tau_slowest(W, T, Dc):
    return 1.0 / (Dc * geo(W, T).mu1)


def washout(W, T, Dc, t, profile):
    """Fraction left (mean over the cross-section, and at the centre) at times t.
    profile 'uniform': uniform start (a step change of the bath).
    profile 'production': the steady profile under uniform production (end of a contraction).
    Also returns the steady excess per unit production, mean and centre, in seconds."""
    g = geo(W, T)
    c = g.c_uniform if profile == "uniform" else g.c_production
    e = np.exp(-Dc * g.mu[None, :] * np.atleast_1d(t)[:, None])
    m0, c0 = (c * g.mean_v).sum(), (c * g.cen_v).sum()
    mean, cen = (e * (c * g.mean_v)[None]).sum(1) / m0, (e * (c * g.cen_v)[None]).sum(1) / c0
    scale = 1.0 / Dc if profile == "production" else 1.0
    return mean, cen, m0 * scale, c0 * scale


def t_cross(W, T, Dc, level, profile="uniform", which=0):
    lo, hi = 0.0, 50 * tau_slowest(W, T, Dc)
    for _ in range(60):
        mid = 0.5 * (lo + hi)
        if washout(W, T, Dc, mid, profile)[which][0] > level: lo = mid
        else: hi = mid
    return hi


class Stagnant:
    """Ellipse (lattice, D_in) in a bath that does not move (D_out), on one quadrant of a
    finite-volume grid: fine and uniform over the ellipse, stretched out to `far` um, no flux at the
    far wall. Unknowns are concentrations; the lattice and the bath are given the same solute space."""
    def __init__(self, W, T, D_in, D_out, far=5000.0, n=40):
        a, b = W / 2.0, T / 2.0
        def edges(s):
            h = s / n
            e = list(np.arange(0, int(1.3 * n) + 1) * h)
            while e[-1] < far:
                h *= 1.08; e.append(e[-1] + h)
            return np.array(e)
        ex, ey = edges(a), edges(b)
        dx, dy = np.diff(ex), np.diff(ey)
        xc, yc = 0.5 * (ex[1:] + ex[:-1]), 0.5 * (ey[1:] + ey[:-1])
        nx, ny = len(dx), len(dy)
        X, Y = np.meshgrid(xc, yc, indexing="ij")
        self.inside = ((X / a) ** 2 + (Y / b) ** 2 < 1.0).ravel()
        Dc = np.where(self.inside, D_in, D_out).reshape(nx, ny)
        V = np.outer(dx, dy)
        idx = np.arange(nx * ny).reshape(nx, ny)
        # conductance of each face: harmonic mean of the two half cells
        gx = dy[None, :] / (dx[:-1, None] / (2 * Dc[:-1, :]) + dx[1:, None] / (2 * Dc[1:, :]))
        gy = dx[:, None] / (dy[None, :-1] / (2 * Dc[:, :-1]) + dy[None, 1:] / (2 * Dc[:, 1:]))
        r = np.concatenate([idx[:-1, :].ravel(), idx[:, :-1].ravel()])
        c = np.concatenate([idx[1:, :].ravel(), idx[:, 1:].ravel()])
        g = np.concatenate([gx.ravel(), gy.ravel()])
        N = nx * ny
        A = sp_.coo_matrix((np.concatenate([g, g, -g, -g]), (np.concatenate([r, c, r, c]), np.concatenate([c, r, r, c]))), shape=(N, N)).tocsc()
        self.M = (sp_.diags(1.0 / V.ravel()) @ A).tocsc()
        self.w = np.where(self.inside, V.ravel(), 0.0); self.w /= self.w.sum()
        self.N = N

    def run(self, c0, t_end, t_eval, source=0.0):
        q = source * self.inside
        sol = solve_ivp(lambda t, y: self.M @ y + q, (0, t_end), c0, method="BDF", jac=lambda t, y: self.M,
                        t_eval=t_eval, rtol=1e-5, atol=1e-10)
        return sol.y

    def rest(self, t_act=T_ACT, rests=(60.0, 180.0, 300.0), t_pre=T_PRE):
        """Produce at unit rate for t_act in a bath that starts clean (activating solution), move to
        a clean bath (relaxing solution), read the mean in the prep at `rests`; after the last one
        move to another clean bath (pre-activating solution) for t_pre.
        Returns the mean excess at the end of the contraction (s, per unit production), the
        fractions of it left at `rests`, and the fraction left at the next activation."""
        c = self.run(np.zeros(self.N), t_act, [t_act], source=1.0)[:, -1]
        m0 = self.w @ c
        c = c * self.inside                                   # fresh bath
        y = self.run(c, rests[-1], list(rests))
        left = (self.w @ y) / m0
        c = y[:, -1] * self.inside                            # fresh bath again
        nxt = (self.w @ self.run(c, t_pre, [t_pre])[:, -1]) / m0
        return m0, left, nxt


# self-check against the circle, where the answers are known in closed form
_c = Ellipse(100.0, 100.0)
_geo[(100.0, 100.0)] = _c
_m, _cc, _m0, _c0 = washout(100.0, 100.0, 1.0, 0.0, "production")
print("== self-check on a circle, R = 50 um: mu1*R^2 = %.4f (exact 5.7832), steady mean excess*8D/R^2 = %.4f (exact 1), centre*4D/R^2 = %.4f (exact 1)"
      % (_c.mu1 * 2500, _m0 * 8 / 2500, _c0 * 4 / 2500))


# ---------------------------------------------------------------- Part 1
dims = {"Beard 2022 mean": (784.0, 137.0, 97.0)}
for lab, folder in PREPS:
    dims[lab] = read_dims(folder)
order = [p[0] for p in PREPS] + ["Beard 2022 mean"]

rows = []
for lab in order:
    L, W, T = dims[lab]
    for sp, (dl, dc, dh) in D.items():
        rows.append([lab, W, T, sp, tau_slowest(W, T, dc), tau_slowest(W, T, dh), tau_slowest(W, T, dl)])
with open(os.path.join(OUT, "time_constants.csv"), "w", newline="") as f:
    w = csv.writer(f); w.writerow(["prep", "W_um", "T_um", "species", "tau_s_central", "tau_s_fastD", "tau_s_slowD"]); w.writerows(rows)

pi_rows = []
for lab in order:
    L, W, T = dims[lab]
    for tag, Dc in zip(("slow", "central", "fast"), D["Pi"]):
        t = np.array([0, 5, 10, 15, 30] + [60 * r for r in REST_MIN], float)
        mean, cen, m0, c0 = washout(W, T, Dc, t, "production")
        t1 = t_cross(W, T, Dc, 0.01, "production"); t01 = t_cross(W, T, Dc, 0.001, "production")
        # steady excess per unit production (mM per mM/s) = m0 (mean), c0 (centre)
        pi_rows.append([lab, tag, Dc, tau_slowest(W, T, Dc), m0, c0, t1, t01] + list(mean[1:]) + list(cen[5:]))
hdr = ["prep", "D_case", "D_um2_s", "tau_s", "mean_excess_s", "centre_excess_s", "t_to_1pct_s", "t_to_0.1pct_s",
       "mean_left_5s", "mean_left_10s", "mean_left_15s", "mean_left_30s"] + \
      ["mean_left_%dmin" % r for r in REST_MIN] + ["centre_left_%dmin" % r for r in REST_MIN]
with open(os.path.join(OUT, "pi_washout.csv"), "w", newline="") as f:
    w = csv.writer(f); w.writerow(hdr); w.writerows(pi_rows)

print("== slowest-mode time constant, s (central D; range fast..slow D)")
print("%-16s" % "prep" + "".join("%-22s" % s for s in D))
for lab in order:
    L, W, T = dims[lab]
    print("%-16s" % lab + "".join("%-22s" % ("%.2f (%.2f-%.2f)" % (tau_slowest(W, T, d[1]), tau_slowest(W, T, d[2]), tau_slowest(W, T, d[0]))) for d in D.values()))
# stagnant bath: check, then all preps
_s = Stagnant(100.0, 100.0, 300.0, 3e5)
_m0, _left, _ = _s.rest(t_act=60.0, rests=(1.0, 3.0))
_ref = washout(100.0, 100.0, 300.0, np.array([1.0, 3.0]), "production")
print("== self-check of the stagnant-bath grid, circle R = 50 um, bath diffusion made 1000x faster: excess %.3f s (held surface %.3f), left at 1 / 3 s %.3f / %.4f (held surface %.3f / %.4f)"
      % (_m0, _ref[2], _left[0], _left[1], _ref[0][0], _ref[0][1]))
stag_rows = []
stag_curve = {}
T_CURVE = np.concatenate([np.linspace(0.5, 10, 20), np.linspace(12, 300, 145)])
print("== Pi in a bath that does not move (D in the bath %d um2/s; contraction %d s, then a clean bath)" % (D_BATH_PI, T_ACT))
for lab in order:
    L, W, T = dims[lab]
    for tag, Dc in zip(("slow", "central", "fast"), D["Pi"]):
        m0, curve, nxt = Stagnant(W, T, Dc, D_BATH_PI).rest(rests=tuple(T_CURVE))
        left = curve[[list(T_CURVE).index(60.0 * m) for m in REST_MIN]]
        if tag == "central":
            stag_curve[lab] = curve
        m_st = washout(W, T, Dc, 0.0, "production")[2]
        late = np.pi * W * T / 4 / (4 * np.pi * D_BATH_PI * 300.0)   # line-source limit at 5 min
        stag_rows.append([lab, tag, Dc, D_BATH_PI, m0, m0 / m_st] + list(left) + [nxt, late])
        print("%-16s %-8s excess at the end %.2f s (%.2f x held surface)  left at 1 / 3 / 5 min: %.2f / %.2f / %.2f %%  at the next activation (5 min + %d s pre-activating): %.3f %%   [line-source limit at 5 min %.2f %%]"
              % (lab, tag, m0, m0 / m_st, 100 * left[0], 100 * left[1], 100 * left[2], T_PRE, 100 * nxt, 100 * late))
with open(os.path.join(OUT, "pi_washout_stagnant.csv"), "w", newline="") as f:
    w = csv.writer(f)
    w.writerow(["prep", "D_case", "D_lattice_um2_s", "D_bath_um2_s", "mean_excess_s", "excess_over_held_surface",
                "mean_left_1min", "mean_left_3min", "mean_left_5min", "mean_left_next_activation", "line_source_limit_5min"])
    w.writerows(stag_rows)
print("== Pi after a contraction (steady production profile)")
for r in pi_rows:
    print("%-16s %-8s tau %.2f s  excess mean/centre %.2f/%.2f mM per mM/s  1%% at %.1f s  0.1%% at %.1f s  left@1min %.1e" % (r[0], r[1], r[3], r[4], r[5], r[6], r[7], r[12]))


# ---------------------------------------------------------------- Part 2
def smooth(x, k):
    k = max(1, int(k)) | 1
    pad = k // 2
    xp = np.pad(x, pad, mode="edge")
    return np.median(np.lib.stride_tricks.sliding_window_view(xp, k), axis=1)


def cross_time(t, y, level, i0, i1, falling):
    """First crossing of level between i0 and i1, linearly interpolated."""
    seg = y[i0:i1]
    idx = np.where(seg < level)[0] if falling else np.where(seg > level)[0]
    if len(idx) == 0 or idx[0] == 0: return np.nan
    j = i0 + idx[0]
    return t[j - 1] + (level - y[j - 1]) * (t[j] - t[j - 1]) / (y[j] - y[j - 1])


def analyse_log(path):
    d = np.loadtxt(path, skiprows=4, usecols=(0, 1, 2))
    t, L, F = d[:, 0] / 1000.0, d[:, 1], d[:, 2]
    dt = np.median(np.diff(t))
    Fs = smooth(F, 0.15 / dt)                     # 150 ms median: removes spikes of the bath change
    moved = np.abs(L - 1.0) > 0.003               # length perturbations of the protocols
    base = np.percentile(Fs, 20)
    res = []
    if not moved.any():
        return t, Fs, res
    # contractions = groups of length perturbations separated by > 30 s
    idx = np.where(moved)[0]
    groups = np.split(idx, np.where(np.diff(idx) > 30 / dt)[0] + 1)
    for g in groups:
        i_first, i_last = g[0], g[-1]
        # plateau before the first perturbation, and after the last one
        P_rise = np.median(Fs[max(0, i_first - int(0.5 / dt)):i_first - int(0.05 / dt)])
        if P_rise - base < 10:                    # relaxed / inhibited run: no active force
            continue
        # ---- rise: search back up to 20 s for the baseline before activation
        i0 = max(0, i_first - int(20 / dt))
        B_rise = np.percentile(Fs[i0:i_first], 5)
        lv = lambda p, B, P: B + p * (P - B)
        # walk back from the plateau to the last time force was below 10 %
        below = np.where(Fs[i0:i_first] < lv(0.1, B_rise, P_rise))[0]
        ia = i0 + (below[-1] if len(below) else 0)
        r20 = cross_time(t, Fs, lv(0.2, B_rise, P_rise), ia, i_first, False)
        r50 = cross_time(t, Fs, lv(0.5, B_rise, P_rise), ia, i_first, False)
        r80 = cross_time(t, Fs, lv(0.8, B_rise, P_rise), ia, i_first, False)
        # ---- had the force levelled when the first protocol started?
        # late slope: change over the last second, as a fraction of the level reached
        e0, e1 = i_first - int(0.5 / dt), i_first - int(0.05 / dt)
        late = (np.median(Fs[e0:e1]) - np.median(Fs[e0 - int(1.0 / dt):e1 - int(1.0 / dt)])) / (P_rise - B_rise)
        P_obs, reached, tau_late = P_rise, 1.0, np.nan
        if late > 0.05:
            # not levelled: extrapolate the plateau with P - A exp(-t/tau), fitted from half force on,
            # and time the rise against the extrapolated plateau
            i50 = np.searchsorted(t, r50)
            tt, yy = t[i50:e1] - t[i50], Fs[i50:e1]
            (Pf, Af, tf), _ = curve_fit(lambda x, P, A, tau: P - A * np.exp(-x / tau), tt, yy,
                                        p0=(1.15 * P_obs, 0.6 * (P_obs - B_rise), 2.0),
                                        bounds=([P_obs, 0.0, 0.2], [3 * P_obs, 3 * P_obs, 20.0]))
            P_rise, tau_late, reached = Pf, tf, (P_obs - B_rise) / (Pf - B_rise)
            def lvl_time(pc):
                level = lv(pc, B_rise, Pf)
                c = cross_time(t, Fs, level, ia, i_first, False)
                return c if np.isfinite(c) else t[i50] - tf * np.log((Pf - level) / Af)
            r20, r80 = lvl_time(0.2), lvl_time(0.8)
        # ---- without a fit: force before the first protocol against the highest isometric force
        # later in the same contraction (0.5 s median, at least 0.5 s after a length change)
        quiet = ~moved[i_first:i_last]
        k5 = int(0.5 / dt)
        quiet &= np.convolve(moved[i_first:i_last].astype(float), np.ones(k5), mode="full")[:i_last - i_first] == 0
        Fq = smooth(Fs[i_first:i_last], 0.5 / dt)[quiet]
        at_most = (P_obs - B_rise) / (max(Fq.max(), P_obs) - B_rise) if quiet.any() else np.nan
        # ---- fall: after the last perturbation
        j1 = min(len(t), i_last + int(25 / dt))
        B_fall = np.median(Fs[min(len(t) - 1, i_last + int(15 / dt)):j1]) if j1 - i_last > int(16 / dt) else np.percentile(Fs[i_last:j1], 5)
        # start of the fall = last time force is above 90 % of the level it recovered to
        seg = Fs[i_last + int(0.3 / dt):j1]
        # recovered level: highest 0.5 s median after the protocol, before the fall
        P_fall = np.max(smooth(seg, 0.5 / dt)[:int(10 / dt)])
        above = np.where(seg > lv(0.9, B_fall, P_fall))[0]
        ib = i_last + int(0.3 / dt) + (above[-1] if len(above) else 0)
        f80 = cross_time(t, Fs, lv(0.8, B_fall, P_fall), ib, j1, True)
        f50 = cross_time(t, Fs, lv(0.5, B_fall, P_fall), ib, j1, True)
        f20 = cross_time(t, Fs, lv(0.2, B_fall, P_fall), ib, j1, True)
        f05 = cross_time(t, Fs, lv(0.05, B_fall, P_fall), ib, j1, True)
        res.append(dict(f95=f05, t_act=t[ia], P_rise=P_rise, B_rise=B_rise, rise_2080=r80 - r20, r50=r50,
                        late=late, reached=reached, at_most=at_most, tau_late=tau_late, P_obs=P_obs,
                        t_fall=t[ib], P_fall=P_fall, B_fall=B_fall, fall_8020=f20 - f80, f50=f50,
                        active_s=t[ib] - t[ia]))
    return t, Fs, res


force_rows, traces = [], []
for lab, folder in PREPS:
    for path in sorted(glob.glob(os.path.join(DATA, folder, "*Log*.txt"))):
        name = os.path.basename(path)
        t, Fs, res = analyse_log(path)
        for k, r in enumerate(res):
            if not (np.isfinite(r["fall_8020"]) and np.isfinite(r["rise_2080"])):
                continue
            force_rows.append([lab, name, k + 1, r["t_act"], r["active_s"], r["P_rise"], r["P_fall"],
                               r["rise_2080"], r["rise_2080"] / np.log(4), r["fall_8020"], r["fall_8020"] / np.log(4),
                               r["late"], r["reached"], r["tau_late"], r["f95"] - r["t_fall"], r["at_most"]])
            traces.append((lab, name, t, Fs, r))
with open(os.path.join(OUT, "force_times.csv"), "w", newline="") as f:
    w = csv.writer(f)
    w.writerow(["prep", "log", "contraction", "t_activation_s", "activated_for_s", "F_before_protocol_kPa",
                "F_before_fall_kPa", "rise_20_80_s", "rise_20_80_over_ln4_s", "fall_80_20_s", "fall_80_20_over_ln4_s",
                "late_rise_fraction_per_s", "fraction_of_plateau_reached", "late_rise_tau_s", "fall_complete_95pct_after_s",
                "fraction_of_later_isometric_max"])
    w.writerows(force_rows)

print("== force rise / fall per contraction")
for r in force_rows:
    print("%-6s %-34s #%d  on for %.1f s  rise20-80 %.2f s  fall80-20 %.2f s  fall done (95 %%) after %.1f s  late rise %+.0f %%/s  of later isometric max %.0f %%  plateau reached %.0f %%%s" % (
        r[0], r[1], r[2], r[4], r[7], r[9], r[14], 100 * r[11], 100 * r[15], 100 * r[12], "  late tau %.1f s (extrapolated)" % r[13] if np.isfinite(r[13]) else ""))

# predicted 80->20 time of the mean concentration after a step change of the bath
pred = {}
for lab in order:
    L, W, T = dims[lab]
    pred[lab] = {sp: [t_cross(W, T, d, 0.2) - t_cross(W, T, d, 0.8) for d in dv] for sp, dv in D.items()}
print("== predicted 80->20 % time of the mean after a bath step, s (slow, central, fast D)")
for lab in order:
    print("%-16s" % lab + "  ".join("%s %.2f/%.2f/%.2f" % (sp, *pred[lab][sp]) for sp in ("Pi", "Ca via EGTA", "ATP")))
print("== centre against mean, Pi left at 1 min (slow D): " + "  ".join("%s %.1e/%.1e" % (r[0], r[-3], r[12]) for r in pi_rows if r[1] == "slow"))
print("== measured medians per prep")
med = {}
for lab, _ in PREPS:
    rr = [r for r in force_rows if r[0] == lab]
    med[lab] = (np.median([r[7] for r in rr]), np.median([r[9] for r in rr]), len(rr))
    L, W, T = dims[lab]
    # D that would reproduce the measured fall if it were pure diffusion (80->20 of the mean)
    D_eq = D["Pi"][1] * pred[lab]["Pi"][1] / med[lab][1]
    print("%-6s n=%d rise20-80 %.2f s  fall80-20 %.2f s  diffusion-equivalent D of the fall: %.0f um2/s" % (lab, med[lab][2], med[lab][0], med[lab][1], D_eq))
    D_rise = D["Ca via EGTA"][1] * pred[lab]["Ca via EGTA"][1] / med[lab][0]
    print("       diffusion-equivalent D of the rise: %.0f um2/s" % D_rise)
    med[lab] += (D_eq,)

# ---------------------------------------------------------------- figures
col = {"03/27": "#1b6ca8", "04/03": "#d1495b", "04/10": "#3a8f5c", "11/19": "#8e5ea2", "Beard 2022 mean": "#555555"}

# Fig 1: Pi left vs time, bath that does not move (solid) against a held surface (dashed)
fig, ax = plt.subplots(figsize=(7.4, 4.8))
tt = np.linspace(0, 300, 1501)
for lab in order:
    L, W, T = dims[lab]
    ax.plot(T_CURVE, stag_curve[lab], color=col[lab], lw=2, label="%s  (ellipse %d x %d um)" % (lab, W, T))
    ax.plot(tt, np.maximum(washout(W, T, D["Pi"][1], tt, "production")[0], 1e-9), color=col[lab], lw=1, ls="--")
ax.set_yscale("log"); ax.set_ylim(1e-4, 1.3); ax.set_xlim(0, 300)
ax.axhline(0.01, color="k", lw=0.7, ls=":"); ax.text(298, 0.0115, "1 % left", ha="right", fontsize=9)
for m in REST_MIN:
    ax.axvline(60 * m, color="k", lw=0.8); ax.text(60 * m - 3, 0.55, "%d min" % m, ha="right", fontsize=9)
ax.text(22, 2.2e-4, "dashed: bath concentration held" + chr(10) + "at the surface (perfect stirring)", fontsize=8.5)
ax.set_xlabel("time in relaxing solution (s)"); ax.set_ylabel("fraction of the accumulated Pi still in the prep (mean)")
ax.set_title("In a bath that does not move, 0.9-2.6 % of the Pi is left after 1 min and 0.2-0.5 % after 5 min", fontsize=10.5)
ax.legend(fontsize=8.5, frameon=False, loc="upper right", bbox_to_anchor=(1.0, 0.86))
fig.tight_layout(); fig.savefig(os.path.join(FIG, "fig1_pi_left.png"), dpi=160); plt.close(fig)

# Fig 2: measured force rise and fall, normalised, against the diffusion prediction
fig, axs = plt.subplots(2, 4, figsize=(12, 6.2), sharey=True)
for k, (lab, _) in enumerate(PREPS):
    L, W, T = dims[lab]
    tp = np.linspace(0, 8, 400)
    lo = washout(W, T, D["Ca via EGTA"][0], tp, "uniform")[0]; hi = washout(W, T, D["Ca via EGTA"][2], tp, "uniform")[0]
    ce = washout(W, T, D["Ca via EGTA"][1], tp, "uniform")[0]
    for row, key, lvl in ((0, "t_act", ("B_rise", "P_rise")), (1, "t_fall", ("B_fall", "P_fall"))):
        ax = axs[row, k]
        for (l2, name, t, Fs, r) in traces:
            if l2 != lab: continue
            sel = (t > r[key] - 1.5) & (t < r[key] + 8)
            ax.plot(t[sel] - r[key], (Fs[sel] - r[lvl[0]]) / (r[lvl[1]] - r[lvl[0]]), color=col[lab], lw=1, alpha=0.7)
        if row == 0:
            ax.fill_between(tp, 1 - hi, 1 - lo, color="k", alpha=0.12, lw=0); ax.plot(tp, 1 - ce, "k", lw=1.5)
            ax.set_title("%s, %d x %d um" % (lab, W, T) + chr(10) + "rise 20-80 %%: %.2f s, n=%d" % (med[lab][0], med[lab][2]), fontsize=9.5)
            ax.set_xlabel("time from the start of the rise (s)")
        else:
            ax.fill_between(tp, hi, lo, color="k", alpha=0.12, lw=0); ax.plot(tp, ce, "k", lw=1.5)
            ax.set_title("fall 80-20 %%: %.2f s" % med[lab][1], fontsize=9.5)
            ax.set_xlabel("time from the start of the fall (s)")
        ax.set_xlim(-1.5, 8); ax.set_ylim(-0.15, 1.3); ax.axhline(0, color="k", lw=0.5); ax.axhline(1, color="k", lw=0.5, ls=":")
axs[0, 0].set_ylabel("force (1 = plateau; extrapolated in 11/19)"); axs[1, 0].set_ylabel("force (1 = before the fall)")
fig.suptitle("Force after the move into activating (top) and relaxing (bottom) solution, against diffusive exchange of a small solute" + chr(10) + "(black: mean concentration in the measured ellipse, D = 200 um2/s; band 100-400)", fontsize=10)
fig.tight_layout(); fig.savefig(os.path.join(FIG, "fig2_force_rise_fall.png"), dpi=130); plt.close(fig)

# Fig 3: time constants by species and prep
fig, ax = plt.subplots(figsize=(7.2, 4.2))
sp_list = ["Pi", "CrP", "ATP", "Ca via EGTA"]
x = np.arange(len(sp_list)); wbar = 0.16
for i, lab in enumerate(order):
    L, W, T = dims[lab]
    c = [tau_slowest(W, T, D[s][1]) for s in sp_list]
    lo = [tau_slowest(W, T, D[s][2]) for s in sp_list]; hi = [tau_slowest(W, T, D[s][0]) for s in sp_list]
    ax.bar(x + (i - 2) * wbar, c, wbar, color=col[lab], label=lab,
           yerr=[np.array(c) - lo, np.array(hi) - c], error_kw=dict(lw=0.8, capsize=2))
ax.set_xticks(x); ax.set_xticklabels(sp_list); ax.set_ylabel("slowest-mode time constant (s)")
ax.set_title("Every small solute equilibrates in seconds; the wide 11/19 prep is about 2x slower than 03/27", fontsize=10)
ax.legend(fontsize=8, frameon=False)
fig.tight_layout(); fig.savefig(os.path.join(FIG, "fig3_time_constants.png"), dpi=160); plt.close(fig)
print("data root:", os.path.abspath(DATA))
