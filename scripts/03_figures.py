"""
Figures for the tacrolimus pharmacogenetics meta-analysis.

Reads the CSV tables written by scripts/01_genetic_models.R and draws the
figures used in the manuscript:

  fig2  evidence base by variant and genetic model
  fig3  pooled fold-change for every variant x model contrast, with 95%
        confidence interval, 95% prediction interval, p and FDR q
  fig4  per-study forest, dominant CYP3A5 model
  fig5  per-study allelic slopes, CYP3A5
  fig6  per-study forest, dominant ABCB1 3435C>T model
  fig7  leave-one-study-out, dominant CYP3A5 model
  fig8  subgroups of the dominant CYP3A5 model, with prediction intervals
  fig9  contour-enhanced funnel plots with Egger and rank-correlation p values

Inputs  : results/C0D_asis_main/tables, results/C0D_asis_sensitivity/tables
Output  : results/figures
Requires: pandas, numpy, matplotlib

Usage (from the repo root, after run_all.R):
    python3 scripts/03_figures.py
    TAC_RESULTS_DIR=/path/to/results python3 scripts/03_figures.py
"""
import os, re, math
import numpy as np, pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.ticker import FixedLocator

BASE = os.environ.get("TAC_RESULTS_DIR", "results")
MAIN = os.path.join(BASE, "C0D_asis_main", "tables")
SENS = os.path.join(BASE, "C0D_asis_sensitivity", "tables")
OUT  = os.path.join(BASE, "figures")
os.makedirs(OUT, exist_ok=True)

plt.rcParams.update({
    "font.family": "DejaVu Sans", "font.size": 9,
    "axes.linewidth": 0.8, "axes.edgecolor": "#333333",
    "xtick.color": "#333333", "ytick.color": "#333333",
})
INK, ACC = "#1a1a1a", "#4a4a4a"

def fmt_p(p):
    if p is None or (isinstance(p, float) and math.isnan(p)): return "—"
    if p < 0.001: return "<0.001"
    if p < 0.1:   return "%.3f" % p
    return "%.2f" % p

def pooled_row(snp, contrast):
    r = gm[(gm.snp == snp) & (gm.contrast == contrast)].iloc[0]
    return float(r.fold_change), float(r.ci_lower), float(r.ci_upper), float(r.p_value), int(r.k_studies)

def diamond(ax, fc, lo, hi, x0, label):
    ax.fill([lo, fc, hi, fc], [-0.75, -0.4, -0.75, -1.1], color=INK)
    ax.text(x0, -0.75, label, va="center", ha="left", fontsize=8, fontweight="bold")

def compact(sid):
    p = str(sid).split("_")
    a = re.sub(r"[^A-Za-z0-9]", "", p[0])
    b = re.sub(r"[^A-Za-z0-9]", "", p[1]) if len(p) > 1 else ""
    return a + b

def dedupe(labels):
    out, seen = [], {}
    counts = pd.Series(labels).value_counts()
    for l in labels:
        if counts[l] > 1:
            seen[l] = seen.get(l, -1) + 1
            out.append(f"{l}{chr(97 + seen[l])}")
        else:
            out.append(l)
    return out

def logaxis(ax, lo, hi, ticks=None):
    from matplotlib.ticker import NullLocator, NullFormatter
    ax.set_xscale("log")
    if ticks is None:
        ticks = [t for t in [0.1,0.2,0.25,0.33,0.5,0.67,1,1.5,2,3,4] if lo <= t <= hi]
    ax.set_xlim(lo, hi)
    ax.xaxis.set_major_locator(FixedLocator(ticks))
    ax.xaxis.set_major_formatter(matplotlib.ticker.FixedFormatter([("%g" % t) for t in ticks]))
    ax.xaxis.set_minor_locator(NullLocator())
    ax.xaxis.set_minor_formatter(NullFormatter())
    ax.axvline(1, color=ACC, lw=0.8, ls=(0, (4, 3)), zorder=1)

def mark_offscale(ax, y, lo, hi):
    """An interval wider than the axis is clipped to the plot edge and then reads as a
    rule across the figure; mark those ends with an arrow so they read as truncated."""
    x0, x1 = ax.get_xlim()
    n = 0
    for yy, l, h in zip(y, np.asarray(lo), np.asarray(hi)):
        if l < x0:
            ax.plot([x0], [yy], marker="<", color=INK, ms=3.4, clip_on=False, zorder=4); n += 1
        if h > x1:
            ax.plot([x1], [yy], marker=">", color=INK, ms=3.4, clip_on=False, zorder=4); n += 1
    return n

def forest(ax, labels, fc, lo, hi, weights=None, sizes=None):
    y = np.arange(len(labels))[::-1]
    if sizes is None:
        sizes = np.full(len(labels), 28.0)
    ax.hlines(y, lo, hi, color=INK, lw=1.0, zorder=2)
    ax.scatter(fc, y, s=sizes, color=INK, marker="s", zorder=3)
    ax.set_yticks(y); ax.set_yticklabels(labels)
    ax.set_ylim(-1, len(labels))
    ax.tick_params(axis="y", length=0)
    for s in ("top", "right", "left"): ax.spines[s].set_visible(False)
    return y

# ---------------------------------------------------------------- Figure 2
# Genetic models summary: every SNP x model contrast on one axis.
gm   = pd.read_csv(os.path.join(MAIN, "genetic_models_table.csv"))
gms  = pd.read_csv(os.path.join(SENS, "genetic_models_table.csv"))
NAME = {"rs776746": "CYP3A5 rs776746", "rs1045642": "ABCB1 3435C>T",
        "rs2032582": "ABCB1 2677G>T/A", "rs1128503": "ABCB1 1236C>T"}
order = ["rs776746", "rs1045642", "rs2032582", "rs1128503"]
rows = []
for snp in order:
    sub = gm[(gm.snp == snp) & (gm.fitted == True)]
    for _, r in sub.iterrows():
        rows.append(dict(snp=snp, model=r.model, contrast=r.contrast, fc=r.fold_change,
                         lo=r.ci_lower, hi=r.ci_upper, p=r.p_value,
                         plo=r.pi_lower, phi=r.pi_upper, q=r.q_value_BH,
                         k=int(r.k_studies), kc=int(r.k_comparisons)))
d = pd.DataFrame(rows)

fig_h = 0.30 * len(d) + 1.9
fig, ax = plt.subplots(figsize=(9.6, fig_h))
labels, ypos, i = [], [], 0
ys = []
for snp in order:
    blk = d[d.snp == snp]
    if blk.empty: continue
    labels.append(NAME[snp]); ys.append(None)
    for _, r in blk.iterrows():
        labels.append(f"   {r.model}:  {r.contrast}")
        ys.append(r)
y = np.arange(len(labels))[::-1]
for yy, r in zip(y, ys):
    if r is None: continue
    if np.isfinite(r.plo) and np.isfinite(r.phi):
        ax.hlines(yy, max(r.plo, 0.30), min(r.phi, 1.60), color="#9aa0a6", lw=0.8,
                  zorder=1, capstyle="butt")
        for xx in (r.plo, r.phi):
            if 0.30 <= xx <= 1.60:
                ax.vlines(xx, yy - 0.16, yy + 0.16, color="#9aa0a6", lw=0.8, zorder=1)
    ax.hlines(yy, r.lo, r.hi, color=INK, lw=1.4, zorder=2)
    ax.scatter(r.fc, yy, s=18 + 2.2 * r.k, color=INK, marker="s", zorder=3)
ax.set_yticks(y); ax.set_yticklabels(labels)
for t, r in zip(ax.get_yticklabels(), ys):
    if r is None: t.set_fontweight("bold")
ax.set_ylim(-1.2, len(labels))
ax.tick_params(axis="y", length=0)
for s in ("top", "right", "left"): ax.spines[s].set_visible(False)
logaxis(ax, 0.30, 1.60, ticks=[0.33, 0.5, 0.67, 1.0, 1.5])
ax.set_xlabel("Fold-change in C0/D, comparison / reference\n(dark line 95% CI, grey line 95% prediction interval), log scale")
tr = matplotlib.transforms.blended_transform_factory(ax.transAxes, ax.transData)
for yy, r in zip(y, ys):
    if r is None: continue
    ax.text(1.05, yy, f"{r.fc:.2f} ({r.lo:.2f}–{r.hi:.2f})", va="center", ha="left",
            fontsize=8, color=INK, transform=tr)
    pitxt = f"{r.plo:.2f}–{r.phi:.2f}" if np.isfinite(r.plo) else "—"
    ax.text(2.12, yy, pitxt, va="center", ha="left", fontsize=8, color="#5f6368", transform=tr)
    ax.text(2.80, yy, fmt_p(r.p), va="center", ha="left", fontsize=8, color=INK, transform=tr)
    ax.text(3.26, yy, fmt_p(r.q), va="center", ha="left", fontsize=8,
            color=(INK if r.q < 0.05 else "#5f6368"), transform=tr)
    ax.text(3.74, yy, f"{r.k}", va="center", ha="left", fontsize=8, color=INK, transform=tr)
hy = len(labels) + 0.1
for xx, h in ((1.05, "Fold-change (95% CI)"), (2.12, "95% PI"), (2.80, "p"),
              (3.26, "q (FDR)"), (3.74, "Studies")):
    ax.text(xx, hy, h, va="center", ha="left", fontsize=8, fontweight="bold", color=INK, transform=tr)
ax.text(-0.02, hy, "Comparison vs reference", va="center", ha="right",
        fontsize=8, fontweight="bold", color=INK, transform=tr)
ax.set_ylim(-1.2, len(labels) + 0.6)
plt.subplots_adjust(left=0.27, right=0.43, top=0.96, bottom=0.13)
fig.savefig(os.path.join(OUT, "fig3_genetic_models.png"), dpi=300)
plt.close(fig)
print("fig3  rows:", len(d))

# ---------------------------------------------------------------- shared loaders
pcs = pd.read_csv(os.path.join(MAIN, "per_study_contrasts.csv"))
pcs["label"] = pcs.study_id.map(compact)

def pooled_from(df):
    """DerSimonian-Laird pooled estimate, for drawing the funnel centre line."""
    w = 1 / df.vi
    fe = (w * df.yi).sum() / w.sum()
    Q = (w * (df.yi - fe) ** 2).sum()
    k = len(df)
    C = w.sum() - (w ** 2).sum() / w.sum()
    t2 = max(0.0, (Q - (k - 1)) / C) if C > 0 else 0.0
    w2 = 1 / (df.vi + t2)
    return (w2 * df.yi).sum() / w2.sum()

def study_level(df):
    """One inverse-variance weighted row per study."""
    out = []
    for sid, g in df.groupby("study_id"):
        w = 1 / g.vi
        yi = (w * g.yi).sum() / w.sum()
        vi = 1 / w.sum()
        out.append(dict(study_id=sid, label=compact(sid), yi=yi, vi=vi,
                        sei=math.sqrt(vi), k=len(g)))
    return pd.DataFrame(out).sort_values("yi")

# ---------------------------------------------------------------- Figure 3
# Allele-level forest: one within-study slope per study, CYP3A5.
sl = pd.read_csv(os.path.join(MAIN, "allele_slopes_rs776746.csv"))
sl["label"] = sl.study_id.map(compact)
sl = sl.sort_values("slope")
sl["label"] = dedupe(sl.label.tolist())
fc, lo, hi = np.exp(sl.slope), np.exp(sl.slope - 1.96 * sl.se), np.exp(sl.slope + 1.96 * sl.se)
step = min(0.26, (8.0 - 1.5) / max(len(sl), 1)); fs = 7.0 if len(sl) > 38 else 8.5
fig, ax = plt.subplots(figsize=(6.6, step * len(sl) + 1.5))
yv = forest(ax, sl.label.tolist(), fc, lo, hi, sizes=(14 + 90 * (1 / sl.se) / (1 / sl.se).max()))
ax.tick_params(axis="y", labelsize=fs)
logaxis(ax, 0.12, 2.2, ticks=[0.125, 0.25, 0.5, 1.0, 2.0])
mark_offscale(ax, yv, lo, hi)
pfc, plo, phi, pp, pk = pooled_row("rs776746", "per variant allele")
diamond(ax, pfc, plo, phi, 0.12, f"Pooled {pfc:.2f} ({plo:.2f}–{phi:.2f}), p {fmt_p(pp)}")
mu2 = math.log(pfc)
ax.set_ylim(-1.6, len(sl))
ax.set_xlabel("Fold-change in C0/D per additional CYP3A5 *1 allele (95% CI), log scale")
plt.subplots_adjust(left=0.22, right=0.97, top=0.98, bottom=0.09)
fig.savefig(os.path.join(OUT, "fig5_allelic_forest_CYP3A5.png"), dpi=300)
plt.close(fig)
print("fig5  studies:", len(sl), "pooled per-allele FC %.3f" % math.exp(mu2))

# ---------------------------------------------------------------- Figure 4
# Funnel plots with pseudo-90/95/99% contours.
SST = pd.read_csv(os.path.join(MAIN, "small_study_tests.csv")).set_index("plot")
def funnel(ax, df, title, snp, contrast, test_key):
    sl_ = study_level(df)
    mu = math.log(pooled_row(snp, contrast)[0])
    semax = max(float(np.percentile(sl_.sei, 85)) * 1.25, float(sl_.sei.median()) * 2.2)
    se_grid = np.linspace(1e-4, semax, 200)
    for z, shade in ((1.645, "#e9e9e9"), (1.96, "#f4f4f4"), (2.576, "#fbfbfb")):
        ax.fill_betweenx(se_grid, np.exp(mu - z * se_grid), np.exp(mu + z * se_grid),
                         color=shade, zorder=0)
    for z in (1.645, 1.96, 2.576):
        ax.plot(np.exp(mu - z * se_grid), se_grid, color="#999999", lw=0.6, ls=(0, (3, 2)), zorder=1)
        ax.plot(np.exp(mu + z * se_grid), se_grid, color="#999999", lw=0.6, ls=(0, (3, 2)), zorder=1)
    ax.scatter(np.exp(sl_.yi), sl_.sei, s=16, color=INK, zorder=3, alpha=0.85)
    ax.axvline(np.exp(mu), color=ACC, lw=0.9, ls=(0, (4, 3)), zorder=2)
    ax.set_ylim(semax, 0)
    ax.set_xscale("log")
    ax.set_ylabel("Standard error of the study estimate")
    ax.set_title(title, fontsize=9, fontweight="bold")
    t = SST.loc[test_key]
    ax.text(0.98, 0.98, f"Egger p = {fmt_p(t.egger_p)}\nRank correlation p = {fmt_p(t.ranktest_p)}",
            transform=ax.transAxes, fontsize=7.5, va="top", ha="right", color=INK,
            bbox=dict(facecolor="white", edgecolor="none", pad=1.5))
    for s in ("top", "right"): ax.spines[s].set_visible(False)
    n_off = int((sl_.sei > semax).sum())
    return n_off, len(sl_)

fig, axes = plt.subplots(1, 2, figsize=(7.2, 3.4))
a, b = pcs[pcs.contrast.str.contains(r"\*1/\*1 \+ \*1/\*3")], pcs[pcs.contrast == "CT + TT vs CC"]
o1, k1 = funnel(axes[0], a, "CYP3A5 rs776746, dominant model", "rs776746",
                "*1/*1 + *1/*3 vs *3/*3", "funnel_CYP3A5_dominant")
o2, k2 = funnel(axes[1], b, "ABCB1 3435C>T, dominant model", "rs1045642",
                "CT + TT vs CC", "funnel_ABCB1_3435_dominant")
for ax in axes:
    ax.set_xlabel("Fold-change in C0/D, comparison / reference")
    ax.xaxis.set_major_locator(FixedLocator([0.25, 0.5, 1.0, 2.0]))
    ax.xaxis.set_major_formatter(matplotlib.ticker.FixedFormatter(["0.25", "0.5", "1", "2"]))
    ax.xaxis.set_minor_locator(matplotlib.ticker.NullLocator())
axes[1].set_ylabel("")
plt.tight_layout()
fig.savefig(os.path.join(OUT, "fig9_funnels.png"), dpi=300)
plt.close(fig)
print("fig9  CYP3A5 k=%d (off-scale %d) | ABCB1 k=%d (off-scale %d)" % (k1, o1, k2, o2))

# ---------------------------------------------------------------- Figure S1
# Per-study forest, CYP3A5 dominant model. One inverse-variance weighted row per
# study so that a study contributing several timepoints appears once.
def study_forest(df, fname, xlab, title, xlim, ticks, snp, contrast):
    s_ = study_level(df)
    fc, lo, hi = np.exp(s_.yi), np.exp(s_.yi - 1.96 * s_.sei), np.exp(s_.yi + 1.96 * s_.sei)
    step = min(0.235, (8.0 - 1.6) / max(len(s_), 1))
    fs = 7.0 if len(s_) > 38 else 8.5
    fig, ax = plt.subplots(figsize=(6.5, step * len(s_) + 1.6))
    prec = 1 / s_.sei
    yv = forest(ax, s_.label.tolist(), fc, lo, hi, sizes=12 + 85 * prec / prec.max())
    ax.tick_params(axis="y", labelsize=fs)
    logaxis(ax, *xlim, ticks=ticks)
    mark_offscale(ax, yv, lo, hi)
    pfc, plo, phi, pp, pk = pooled_row(snp, contrast)
    diamond(ax, pfc, plo, phi, xlim[0], f"Pooled {pfc:.2f} ({plo:.2f}–{phi:.2f}), p {fmt_p(pp)}")
    ax.set_ylim(-1.7, len(s_))
    ax.set_xlabel(xlab)
    ax.set_title(title, fontsize=9, fontweight="bold", loc="left")
    plt.subplots_adjust(left=0.24, right=0.97, top=0.965, bottom=0.075)
    fig.savefig(os.path.join(OUT, fname), dpi=300)
    plt.close(fig)
    return len(s_)

n = study_forest(a, "fig4_forest_CYP3A5_dominant.png",
                 "Fold-change in C0/D, *1/*1 + *1/*3 vs *3/*3 (95% CI), log scale",
                 "CYP3A5 rs776746, dominant model", (0.12, 2.6), [0.125, 0.25, 0.5, 1, 2],
                 "rs776746", "*1/*1 + *1/*3 vs *3/*3")
print("fig4  studies:", n)

n = study_forest(b, "fig6_forest_ABCB1_3435_dominant.png",
                 "Fold-change in C0/D, CT + TT vs CC (95% CI), log scale",
                 "ABCB1 3435C>T, dominant model", (0.45, 2.4), [0.5, 0.67, 1, 1.5, 2],
                 "rs1045642", "CT + TT vs CC")
print("fig6  studies:", n)

# ---------------------------------------------------------------- Figure S2
loo = pd.read_csv(os.path.join(MAIN, "leave_one_out_cyp3a5_dominant.csv"))
loo["label"] = loo.omitted.map(compact)
loo = loo.sort_values("fold_change")
pooled = float(pd.read_csv(os.path.join(MAIN, "genetic_models_table.csv")).query(
    "snp=='rs776746' and model=='dominant'").fold_change.iloc[0])
lstep = min(0.205, (8.0 - 1.5) / max(len(loo), 1))
fig, ax = plt.subplots(figsize=(6.5, lstep * len(loo) + 1.5))
y = np.arange(len(loo))[::-1]
ax.axvspan(pooled * 0.98, pooled * 1.02, color="#eeeeee", zorder=0)
ax.hlines(y, loo.ci_lower, loo.ci_upper, color=INK, lw=0.9, zorder=2)
ax.scatter(loo.fold_change, y, s=14, color=INK, zorder=3)
ax.axvline(pooled, color=ACC, lw=0.9, ls=(0, (4, 3)), zorder=1)
ax.set_yticks(y); ax.set_yticklabels(loo.label.tolist(), fontsize=6.6)
ax.tick_params(axis="y", length=0)
for s in ("top", "right", "left"): ax.spines[s].set_visible(False)
logaxis(ax, 0.42, 0.72, ticks=[0.45, 0.5, 0.55, 0.6, 0.7])
for yy, (_, r) in zip(y, loo.iterrows()):
    ax.text(0.735, yy, f"{r.fold_change:.3f} ({r.ci_lower:.3f}–{r.ci_upper:.3f})  p {fmt_p(r.p_value)}",
            va="center", ha="left", fontsize=6.2, color=INK, clip_on=False)
ax.set_ylim(-1, len(loo))
ax.set_xlabel("Pooled fold-change, *1/*1 + *1/*3 vs *3/*3, named study omitted (95% CI)")
ax.set_title("CYP3A5 rs776746, dominant model — leave-one-study-out",
             fontsize=9, fontweight="bold", loc="left")
plt.subplots_adjust(left=0.22, right=0.66, top=0.96, bottom=0.07)
fig.savefig(os.path.join(OUT, "fig7_leave_one_out.png"), dpi=300)
plt.close(fig)
print("fig7  iterations:", len(loo), "range %.3f-%.3f" % (loo.fold_change.min(), loo.fold_change.max()))

# ================================================================= Document B extras
# Figure 2 and Figure 8 exist only in the expanded document.

# ---------------------------------------------------------------- Figure 2
# The evidence base: how many studies and comparisons each variant contributes,
# and how that splits across the four genetic models.
MODELS = ["codominant", "dominant", "recessive", "allelic"]
ev = []
for snp in order:
    blk = gm[(gm.snp == snp)]
    if blk.empty:
        continue
    row = {"snp": NAME[snp]}
    for m in MODELS:
        sel = blk[(blk.model == m) & (blk.fitted == True)]
        row[m] = int(sel.k_studies.max()) if len(sel) else 0
    tot = pcs[pcs.snp == snp]
    row["studies"] = tot.study_id.nunique()
    row["comparisons"] = len(tot)
    ev.append(row)
ev = pd.DataFrame(ev)

fig, axes = plt.subplots(1, 2, figsize=(7.2, 0.46 * len(ev) + 1.9),
                         gridspec_kw={"width_ratios": [1.0, 1.25]})
y = np.arange(len(ev))[::-1]

ax = axes[0]
ax.barh(y, ev.studies, height=0.52, color=INK, zorder=2)
ax.barh(y, ev.comparisons, height=0.52, color="#c9c9c9", zorder=1)
ax.set_yticks(y); ax.set_yticklabels(ev.snp)
ax.set_xlabel("Studies and comparisons")
ax.tick_params(axis="y", length=0)
for s in ("top", "right", "left"): ax.spines[s].set_visible(False)
for yy, r in zip(y, ev.itertuples()):
    ax.text(r.comparisons + max(ev.comparisons) * 0.02, yy, "%d / %d" % (r.studies, r.comparisons),
            va="center", ha="left", fontsize=8, color=INK)
ax.set_xlim(0, max(ev.comparisons) * 1.30)
ax.legend(handles=[plt.Rectangle((0, 0), 1, 1, color=INK),
                   plt.Rectangle((0, 0), 1, 1, color="#c9c9c9")],
          labels=["Studies", "Comparisons"], frameon=False, fontsize=8,
          loc="lower right", bbox_to_anchor=(1.02, -0.02))

ax = axes[1]
w = 0.19
shades = ["#1a1a1a", "#5a5a5a", "#949494", "#c9c9c9"]
for j, (m, sh) in enumerate(zip(MODELS, shades)):
    ax.barh(y + (1.5 - j) * w, ev[m], height=w, color=sh, zorder=2,
            label=m.capitalize())
ax.set_yticks(y); ax.set_yticklabels([])
ax.set_xlabel("Studies contributing to each genetic model")
ax.tick_params(axis="y", length=0)
for s in ("top", "right", "left"): ax.spines[s].set_visible(False)
ax.legend(frameon=False, fontsize=8, ncol=2, loc="lower right")
ax.set_xlim(0, max(ev[MODELS].max()) * 1.25)
plt.tight_layout()
fig.savefig(os.path.join(OUT, "fig2_evidence_base.png"), dpi=300)
plt.close(fig)
print("fig2  variants:", len(ev), "| CYP3A5 studies:", int(ev.studies.iloc[0]))

# ---------------------------------------------------------------- Figure 8
# Subgroups of the dominant CYP3A5 model, as a forest rather than a table alone.
sub = pd.read_csv(os.path.join(MAIN, "subgroups_cyp3a5_dominant.csv"))
GROUP = {"organ_clean": "Organ", "age": "Recipient age",
         "time_window": "Time after transplant", "ancestry": "Ancestry"}
dom_row = gm[(gm.snp == "rs776746") & (gm.model == "dominant")].iloc[0]

rows = [dict(kind="head", label="All studies"),
        dict(kind="est", label="All studies", k=int(dom_row.k_studies),
             fc=dom_row.fold_change, lo=dom_row.ci_lower, hi=dom_row.ci_upper,
             plo=dom_row.pi_lower, phi=dom_row.pi_upper, p=dom_row.p_value)]
for var in ("organ_clean", "age", "time_window", "ancestry"):
    blk = sub[sub.subgroup_var == var]
    if blk.empty:
        continue
    rows.append(dict(kind="head", label=GROUP[var]))
    for _, r in blk.iterrows():
        # a stratum of two studies returns an interval too narrow to be credible;
        # it is shown as not estimable in the table and omitted from the plot
        if r.k_studies < 3:
            rows.append(dict(kind="none", label=r.subgroup, k=int(r.k_studies)))
            continue
        rows.append(dict(kind="est", label=r.subgroup, k=int(r.k_studies),
                         fc=r.fold_change, lo=r.ci_lower, hi=r.ci_upper,
                         plo=r.pi_lower, phi=r.pi_upper, p=r.p_value))
rows = [r for r in rows if not (r["kind"] == "head" and r["label"] == "All studies")]

fig, ax = plt.subplots(figsize=(8.8, 0.285 * len(rows) + 1.5))
y = np.arange(len(rows))[::-1]
trs = matplotlib.transforms.blended_transform_factory(ax.transAxes, ax.transData)
labels = []
for yy, r in zip(y, rows):
    if r["kind"] == "head":
        labels.append(r["label"]); continue
    labels.append("   " + r["label"])
    if r["kind"] == "none":
        ax.text(1.05, yy, "%d studies, interval not reliable" % r["k"], va="center",
                ha="left", fontsize=8, color=ACC, style="italic", transform=trs)
        continue
    if (np.isfinite(r.get("plo", np.nan)) and np.isfinite(r.get("phi", np.nan))
            and r["k"] >= 5):
        ax.hlines(yy, max(r["plo"], 0.33), min(r["phi"], 1.75), color="#9aa0a6",
                  lw=0.8, zorder=1)
        for xx in (r["plo"], r["phi"]):
            if 0.33 <= xx <= 1.75:
                ax.vlines(xx, yy - 0.16, yy + 0.16, color="#9aa0a6", lw=0.8, zorder=1)
    ax.hlines(yy, r["lo"], r["hi"], color=INK, lw=1.4, zorder=2)
    ax.scatter(r["fc"], yy, s=18 + 2.2 * r["k"], color=INK, marker="s", zorder=3)
    ax.text(1.05, yy, "%.3f (%.3f–%.3f)" % (r["fc"], r["lo"], r["hi"]),
            va="center", ha="left", fontsize=8, color=INK, transform=trs)
    pitxt = ("%.3f–%.3f" % (r["plo"], r["phi"])) if (np.isfinite(r.get("plo", np.nan))
             and r["k"] >= 5) else "—"
    ax.text(1.98, yy, pitxt, va="center", ha="left", fontsize=8, color="#5f6368", transform=trs)
    ax.text(2.70, yy, fmt_p(r["p"]), va="center", ha="left", fontsize=8, color=INK, transform=trs)
    ax.text(3.10, yy, "%d" % r["k"], va="center", ha="left", fontsize=8, color=INK, transform=trs)
ax.axvspan(dom_row.ci_lower, dom_row.ci_upper, color="#eeeeee", zorder=0)
ax.set_yticks(y); ax.set_yticklabels(labels)
for t, r in zip(ax.get_yticklabels(), rows):
    if r["kind"] == "head": t.set_fontweight("bold")
ax.set_ylim(-1, len(rows))
ax.tick_params(axis="y", length=0)
for s in ("top", "right", "left"): ax.spines[s].set_visible(False)
logaxis(ax, 0.33, 1.75, ticks=[0.33, 0.5, 0.67, 1.0, 1.5])
ax.set_xlabel("Fold-change in C0/D, *1/*1 + *1/*3 (comparison) vs *3/*3 (reference)\n(dark line 95% CI, grey line 95% prediction interval)")
for xx, h in ((1.02, "Fold-change (95% CI)"), (1.98, "95% PI"), (2.70, "p"),
              (3.10, "Studies")):
    ax.text(xx, len(rows) - 0.55, h, va="center", ha="left", fontsize=8,
            fontweight="bold", color=INK, transform=trs)
ax.set_ylim(-1, len(rows) + 0.3)
plt.subplots_adjust(left=0.21, right=0.40, top=0.96, bottom=0.14)
fig.savefig(os.path.join(OUT, "fig8_subgroups.png"), dpi=300)
plt.close(fig)
print("fig8  strata:", sum(1 for r in rows if r["kind"] == "est"))
