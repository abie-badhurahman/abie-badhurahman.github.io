"""Monte Carlo example: sulfate concentration in seepage from a PAF coal dump.
Synthetic, illustrative inputs only. Reproduces every number and the figure in the post.
Requires numpy, scipy, matplotlib.  Run:  python mc_dump_seepage.py
"""
import numpy as np
from scipy import stats
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

N = 10_000
P, A = 2.5, 50_000            # rainfall (m/yr), dump footprint (m2) - fixed
LIMIT = 2000                  # illustrative threshold (mg/L), not a regulatory limit


def draw(rng, n):
    """Independent draws of the four uncertain inputs."""
    return dict(
        R=rng.lognormal(np.log(0.15), 0.8, n),       # SO4 release rate, kg/t/yr
        M=rng.normal(1.2e6, 0.15e6, n),              # PAF mass, t
        f_fl=rng.beta(2, 3, n),                       # fraction of released SO4 flushed
        f_inf=rng.uniform(0.05, 0.30, n),             # cover infiltration fraction
    )


def iman_conover(x, y, rho, rng):
    """Reorder y so its rank correlation with x is about rho (Iman & Conover 1982).
    Marginals are unchanged; only the pairing changes."""
    n = len(x)
    z1 = rng.standard_normal(n)
    z2 = rho * z1 + np.sqrt(1 - rho**2) * rng.standard_normal(n)
    xs, ys = np.sort(x), np.sort(y)
    r1, r2 = stats.rankdata(z1, "ordinal") - 1, stats.rankdata(z2, "ordinal") - 1
    return xs[r1.astype(int)], ys[r2.astype(int)]


def conc(d):
    Q = P * d["f_inf"] * A                            # seepage, m3/yr
    return d["R"] * d["M"] * d["f_fl"] / Q * 1000     # kg/m3 -> mg/L


def summary(C, label):
    p5, p50, p95 = np.percentile(C, [5, 50, 95])
    print(f"{label:28s} P5 {p5:7.0f}  P50 {p50:7.0f}  P95 {p95:7.0f}  "
          f"mean {C.mean():7.0f}  P(C>{LIMIT}) {np.mean(C > LIMIT):.3f}")


rng = np.random.default_rng(42)
d = draw(rng, N)
C = conc(d)
summary(C, "Independent inputs")

# Single 'best-guess' runs, for comparison
central = dict(R=0.15, M=1.2e6, f_fl=0.4, f_inf=0.175)          # medians/means
print("Central-value run (R median):", round(conc(central)))
central_mean = dict(central, R=0.15 * np.exp(0.8**2 / 2))         # lognormal mean
print("Central-value run (R mean):  ", round(conc(central_mean)))

# Rank-correlation sensitivity
rho_s = {k: stats.spearmanr(v, C).statistic for k, v in d.items()}
print("Spearman with C:", {k: round(v, 2) for k, v in rho_s.items()})

# Correlated case: wetter dumps flush more -> f_inf and f_fl positively correlated
dc = dict(d)
dc["f_inf"], dc["f_fl"] = iman_conover(d["f_inf"], d["f_fl"], 0.6, np.random.default_rng(7))
Cc = conc(dc)
print("achieved rank corr f_inf-f_fl:", round(stats.spearmanr(dc["f_inf"], dc["f_fl"]).statistic, 2))
summary(Cc, "f_inf-f_fl rank corr ~0.6")

# Convergence of P95 with N
for n in (100, 1000, 10_000, 100_000):
    reps = [np.percentile(conc(draw(np.random.default_rng(s), n)), 95) for s in range(30)]
    print(f"N={n:>6}: P95 = {np.mean(reps):7.0f} +/- {np.std(reps):5.0f} (30 repeats)")

# ---------------- figure ----------------
T, G, Rr, Gy = "#1f5f5b", "#c9a227", "#b5523b", "#8a8a8a"
plt.rcParams.update({"font.size": 9, "axes.spines.top": False, "axes.spines.right": False,
                     "font.family": "DejaVu Sans"})
fig = plt.figure(figsize=(12, 6.6))
gs = fig.add_gridspec(2, 4, hspace=0.55, wspace=0.38)

ins = [("R", "(a) SO$_4$ release rate R\nlognormal, median 0.15", "kg/t/yr", True),
       ("M", "(b) PAF mass M\nnormal, 1.2 ± 0.15 Mt", "Mt", False),
       ("f_fl", "(c) Flushed fraction f$_{fl}$\nbeta(2, 3)", "–", False),
       ("f_inf", "(d) Infiltration fraction f$_{inf}$\nuniform 0.05–0.30", "–", False)]
for i, (k, title, unit, logx) in enumerate(ins):
    ax = fig.add_subplot(gs[0, i])
    v = d[k] / 1e6 if k == "M" else d[k]
    bins = np.logspace(np.log10(v.min()), np.log10(v.max()), 40) if logx else 40
    ax.hist(v, bins=bins, color=T, alpha=.85, edgecolor="white", linewidth=.3)
    if logx: ax.set_xscale("log")
    ax.set_title(title, fontsize=9, loc="left")
    ax.set_xlabel(unit); ax.set_yticks([])

# (e) output histogram
ax = fig.add_subplot(gs[1, 0:2])
bins = np.logspace(np.log10(C.min()), np.log10(C.max()), 60)
ax.hist(C, bins=bins, color=T, alpha=.85, edgecolor="white", linewidth=.3)
ax.set_xscale("log"); ax.set_yticks([])
p5, p50, p95 = np.percentile(C, [5, 50, 95])
ymax = ax.get_ylim()[1] * 1.5
ax.set_ylim(0, ymax)
for x, lab, c, ls, h in [(p5, f"P5  {p5:,.0f}", Gy, ":", .97), (p50, f"P50  {p50:,.0f}", T, "-", .97),
                         (C.mean(), f"mean  {C.mean():,.0f}", G, "--", .86), (p95, f"P95  {p95:,.0f}", Gy, ":", .97)]:
    ax.axvline(x, color=c, ls=ls, lw=1.4)
    ax.text(x, ymax * h, lab, ha="center", va="top", fontsize=8, color=c if c != Gy else "#555",
            bbox=dict(fc="white", ec="none", pad=1.5))
ax.axvline(LIMIT, color=Rr, lw=1.6)
ax.text(LIMIT * .9, ymax * .74, f"threshold {LIMIT:,} mg/L", ha="right", va="top", fontsize=8, color=Rr,
        bbox=dict(fc="white", ec="none", pad=1.5))
ax.set_title(f"(e) Seepage SO$_4$, {N:,} runs  (independent inputs)", fontsize=9, loc="left")
ax.set_xlabel("SO$_4$ (mg/L, log scale)")

# (f) exceedance curve, independent vs correlated
ax = fig.add_subplot(gs[1, 2])
for arr, c, lab in [(C, T, "independent"), (Cc, G, "f$_{inf}$–f$_{fl}$ ρ≈0.6")]:
    s = np.sort(arr); ax.plot(s, 1 - np.arange(1, len(s) + 1) / len(s), color=c, lw=1.8, label=lab)
ax.axvline(LIMIT, color=Rr, lw=1.2)
pe, pc = np.mean(C > LIMIT), np.mean(Cc > LIMIT)
ax.annotate(f"independent: {pe:.2f}", (LIMIT, pe), xytext=(10, 10), textcoords="offset points", color=T, fontsize=8)
ax.annotate(f"correlated: {pc:.2f}", (LIMIT, pc), xytext=(10, -2), textcoords="offset points", color="#8a6d10", fontsize=8)
ax.set_xscale("log"); ax.set_ylim(0, 1)
ax.set_xlabel("SO$_4$ (mg/L)"); ax.set_ylabel("P(C > x)")
ax.set_title("(f) Exceedance probability", fontsize=9, loc="left")
ax.legend(frameon=False, fontsize=7.5, loc="lower left")

# (g) sensitivity
ax = fig.add_subplot(gs[1, 3])
order = sorted(rho_s, key=lambda k: abs(rho_s[k]))
names = {"R": "R", "M": "M", "f_fl": "f$_{fl}$", "f_inf": "f$_{inf}$"}
vals = [rho_s[k] for k in order]
ax.barh([names[k] for k in order], vals, color=[T if v > 0 else Rr for v in vals])
for y, v in enumerate(vals):
    ax.text(v + (.03 if v > 0 else -.03), y, f"{v:+.2f}", va="center",
            ha="left" if v > 0 else "right", fontsize=8)
ax.axvline(0, color="k", lw=.6); ax.set_xlim(-1, 1)
ax.set_xlabel("Spearman ρ with SO$_4$")
ax.set_title("(g) What drives the spread", fontsize=9, loc="left")

fig.text(0.01, 0.005, "Model: C = R·M·f$_{fl}$ / (P·f$_{inf}$·A) × 1000,  P = 2.5 m/yr, A = 5 ha.  "
         "Synthetic inputs for illustration only.", fontsize=7.5, color="#555")
fig.savefig("monte-carlo-dump-seepage.jpg", dpi=170, bbox_inches="tight", pil_kwargs={"quality": 90})
print("saved monte-carlo-dump-seepage.jpg")
