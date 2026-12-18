"""Step 5: figures (PNG), Tableau-ready CSV extracts, and a self-contained Plotly dashboard.

Reads the CSVs written by 04_signals.py. Run:  python scripts/05_report.py
"""
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
import plotly.graph_objects as go  # noqa: E402
from plotly.subplots import make_subplots  # noqa: E402

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "outputs"
FIG = OUT / "figures"
TAB = OUT / "tableau"

# validated reference palette (light mode), categorical slots in fixed order
SERIES = ["#257de0", "#f47230", "#00b894", "#f2a600", "#ee7fac", "#008a17", "#6a4ce2", "#ec4647"]
SIGNAL, MUTED, TEXT, TEXT2, GRID = "#257de0", "#b8b8b8", "#191919", "#666666", "#e6e6e6"
DRUGS6 = ["SEMAGLUTIDE", "TIRZEPATIDE", "LIRAGLUTIDE", "DULAGLUTIDE", "EXENATIDE", "LIXISENATIDE"]
DRUG_ORDER = DRUGS6 + ["GLP-1 RA (class)"]
NICE = {d: d.title() for d in DRUG_ORDER}
NICE["TIRZEPATIDE"] = "Tirzepatide (GIP/GLP-1)"
NICE["GLP-1 RA (class)"] = "GLP-1 RA class"

plt.rcParams.update({
    "font.size": 11, "axes.titlesize": 13, "axes.labelsize": 11, "axes.edgecolor": GRID,
    "axes.labelcolor": TEXT2, "xtick.color": TEXT2, "ytick.color": TEXT2, "axes.grid": True,
    "grid.color": GRID, "grid.linewidth": 0.8, "axes.spines.top": False,
    "axes.spines.right": False, "figure.dpi": 110, "savefig.dpi": 150,
    "savefig.bbox": "tight", "text.color": TEXT,
})


def load():
    sig = pd.read_csv(OUT / "signals_all.csv")
    esi = pd.read_csv(OUT / "signals_esi.csv")
    sens = pd.read_csv(OUT / "sensitivity_summary.csv")
    sens_esi = pd.read_csv(OUT / "sensitivity_esi.csv")
    trend = pd.read_csv(OUT / "trend_quarterly.csv")
    return sig, esi, sens, sens_esi, trend


def clinical(sig):
    """Signals for ranking: non-noise PTs flagged by >=2 methods."""
    return sig[sig.signal_ranked.astype(bool)]


# ---------------------------------------------------------------- figure 1
def fig_top20(sig):
    fig, axes = plt.subplots(2, 3, figsize=(18, 13))
    for ax, drug in zip(axes.flat, DRUGS6):
        d = clinical(sig[sig.drug == drug]).nlargest(20, "a").iloc[::-1]
        flagged = d.is_intended_effect.astype(bool) | d.is_indication_related.astype(bool)
        labels = [f"{p} (flag)" if f else p for p, f in zip(d.pt, flagged)]
        ax.barh(labels, d.a, color=[MUTED if f else SIGNAL for f in flagged], height=0.7)
        for y, (a, r) in enumerate(zip(d.a, d.ror)):
            ax.text(a, y, f"  ROR {r:.1f}", va="center", fontsize=8.5, color=TEXT2)
        ax.set_title(f"{NICE[drug]}", loc="left", fontweight="bold")
        ax.set_xlabel("Cases (a)")
        ax.tick_params(axis="y", labelsize=9)
        ax.grid(axis="y", visible=False)
        ax.set_xlim(0, d.a.max() * 1.35 if len(d) else 1)
    fig.suptitle("Top 20 signals per GLP-1 RA by case count (non-clinical PTs excluded, "
                 "signal = 2 of 3 methods; grey '(flag)' = intended effect or indication-related)", x=0.01, ha="left", fontsize=14)
    fig.tight_layout()
    fig.savefig(FIG / "01_top20_signals_per_drug.png")
    plt.close(fig)


# ---------------------------------------------------------------- figure 2
def fig_volcano(sig):
    fig, axes = plt.subplots(2, 3, figsize=(17, 10), sharex=True, sharey=True)
    s = sig[~sig.is_noise.astype(bool)].copy()
    s["log2ror"] = np.log2(s.ror)
    s["nlp"] = s.neg_log10_p.clip(lower=0.01)
    for ax, drug in zip(axes.flat, DRUGS6):
        d = s[s.drug == drug]
        for flag, col, lab, z in [(False, MUTED, "Not a signal", 1), (True, SIGNAL, "Signal", 2)]:
            dd = d[d.signal == flag]
            ax.scatter(dd.log2ror, dd.nlp, s=8 + 3 * np.sqrt(dd.a), c=col, alpha=0.65,
                       edgecolors="white", linewidths=0.4, label=lab, zorder=z)
        # label the strongest few: largest chi-square, then highest ROR among a >= 50
        top = pd.concat([d[d.signal].nlargest(3, "nlp"),
                         d[d.signal & (d.a >= 50)].nlargest(3, "log2ror")]).drop_duplicates("pt")
        for k, (_, r) in enumerate(top.iterrows()):
            ax.annotate(r.pt, (r.log2ror, r.nlp), fontsize=8, color=TEXT,
                        xytext=(6, -12 if k % 2 else 6), textcoords="offset points",
                        arrowprops=dict(arrowstyle="-", color=TEXT2, lw=0.5))
        ax.axvline(1, color=TEXT2, lw=0.8, ls="--")
        ax.set_title(NICE[drug], loc="left", fontweight="bold")
        ax.set_yscale("log")
    for ax in axes[1]:
        ax.set_xlabel("log2 ROR")
    for ax in axes[:, 0]:
        ax.set_ylabel("-log10 p (Yates chi-square, log scale)")
    axes[0, 0].legend(frameon=False, loc="upper left")
    fig.suptitle("Volcano plot: disproportionality vs. statistical strength (point size = cases)",
                 x=0.01, ha="left", fontsize=14)
    fig.tight_layout()
    fig.savefig(FIG / "02_volcano.png")
    plt.close(fig)


# ---------------------------------------------------------------- figure 3
def fig_forest(esi):
    g = esi[esi.level == "ESI group"]
    groups = list(dict.fromkeys(g.term))
    ncol = 4
    nrow = int(np.ceil(len(groups) / ncol))
    fig, axes = plt.subplots(nrow, ncol, figsize=(19, 4.2 * nrow), sharey=True)
    for ax, grp in zip(axes.flat, groups):
        d = g[g.term == grp].set_index("drug").reindex(DRUG_ORDER)
        y = np.arange(len(DRUG_ORDER))[::-1]
        for yi, (_, r) in zip(y, d.iterrows()):
            if pd.isna(r.ror):
                ax.text(0.5, yi, "no cases", fontsize=8, color=TEXT2, va="center", ha="center",
                        transform=ax.get_yaxis_transform())
                continue
            col = SIGNAL if r.signal else MUTED
            ax.plot([r.ror_lci, r.ror_uci], [yi, yi], color=col, lw=2, solid_capstyle="round")
            ax.plot(r.ror, yi, "o", color=col, ms=7, mec="white", mew=1.5)
            ax.text(1.02, yi, f"a={int(r.a)}", transform=ax.get_yaxis_transform(),
                    fontsize=8, color=TEXT2, va="center")
        ax.axvline(1, color=TEXT2, lw=0.9)
        ax.set_xscale("log")
        ax.set_title(grp, loc="left", fontsize=11.5, fontweight="bold")
        ax.set_yticks(y, [NICE[d] for d in DRUG_ORDER])
        ax.grid(axis="y", visible=False)
        ax.set_xlabel("ROR (95% CI, log scale)")
    for ax in list(axes.flat)[len(groups):]:
        ax.axis("off")
    fig.suptitle("Events of special interest: ROR with 95% CI by drug "
                 "(blue = signal by 2 of 3 methods, grey = not a signal)",
                 x=0.01, ha="left", fontsize=14)
    fig.tight_layout()
    fig.savefig(FIG / "03_forest_esi.png")
    plt.close(fig)


# ---------------------------------------------------------------- figure 4
def fig_trend(trend):
    t = trend[trend.source == "top5_signal"]
    fig, ax = plt.subplots(figsize=(13, 6.5))
    labels = []
    for i, ((drug, term), d) in enumerate(t.groupby(["drug", "term"], sort=False)):
        d = d.sort_values("quarter")
        ax.plot(d.quarter, d.cases, color=SERIES[i], lw=2, marker="o", ms=5,
                label=f"{term} ({NICE[drug]})")
        labels.append((d.quarter.iloc[-1], d.cases.iloc[-1], f"{term}", SERIES[i]))
    ax.set_ylabel("Cases received by FDA (initial receipt quarter)")
    ax.set_xlabel("")
    ax.tick_params(axis="x", rotation=45)
    ax.legend(frameon=False, loc="upper left", fontsize=10)
    ax.set_title("Quarterly reporting for the 5 largest drug-event signals",
                 loc="left", fontsize=14)
    fig.tight_layout()
    fig.savefig(FIG / "04_quarterly_trend_top5.png")
    plt.close(fig)


# ---------------------------------------------------------------- figure 5
def fig_sensitivity(sens):
    cols = ["exclude_lawyer", "us_only", "hcp_only", "active_comparator"]
    names = {"exclude_lawyer": "Exclude lawyer reports", "us_only": "US reports only",
             "hcp_only": "Health professionals only",
             "active_comparator": "Active comparator (SGLT2i/DPP-4i)"}
    rows = DRUG_ORDER + ["ESI groups (all drugs)"]
    p = sens.pivot_table(index="drug", columns="analysis", values="pct_retained").reindex(rows)
    fig, ax = plt.subplots(figsize=(14, 6.5))
    x = np.arange(len(rows))
    w = 0.2
    for i, c in enumerate(cols):
        ax.bar(x + (i - 1.5) * w, p[c], width=w - 0.02, color=SERIES[i], label=names[c])
    ax.set_xticks(x, [NICE.get(r, "ESI groups\n(all drugs)") for r in rows], rotation=0, fontsize=9.5)
    ax.set_ylabel("% of main-analysis signals retained")
    ax.set_ylim(0, 105)
    ax.grid(axis="x", visible=False)
    ax.legend(frameon=False, ncol=4, loc="upper center", bbox_to_anchor=(0.5, 1.08))
    ax.set_title("Sensitivity analyses: share of signals that remain signals", loc="left",
                 fontsize=14, pad=34)
    fig.tight_layout()
    fig.savefig(FIG / "05_sensitivity_retention.png")
    plt.close(fig)


# ---------------------------------------------------------------- Tableau extracts
def tableau(sig, esi, sens, sens_esi, trend):
    s = sig.copy()
    s["drug_display"] = s.drug.map(NICE)
    s["log2_ror"] = np.log2(s.ror)
    s[["drug", "drug_display", "pt", "a", "b", "c", "d", "n_drug", "N", "prr", "prr_lci",
       "prr_uci", "ror", "ror_lci", "ror_uci", "chi2_yates", "p_value", "ic", "ic025",
       "sig_evans", "sig_ror", "sig_ic", "n_methods", "signal", "is_noise",
       "is_intended_effect", "is_indication_related", "signal_ranked", "log2_ror",
       "neg_log10_p"]].to_csv(TAB / "signals_long.csv", index=False, float_format="%.5g")
    e = esi.copy()
    e["drug_display"] = e.drug.map(NICE)
    e.to_csv(TAB / "esi_long.csv", index=False, float_format="%.5g")
    sens_esi.assign(drug_display=sens_esi.drug.map(NICE)).to_csv(
        TAB / "sensitivity_esi_long.csv", index=False, float_format="%.5g")
    sens.to_csv(TAB / "sensitivity_summary.csv", index=False)
    trend.assign(drug_display=trend.drug.map(NICE)).to_csv(
        TAB / "trend_quarterly_long.csv", index=False, float_format="%.5g")
    pd.read_csv(OUT / "cleaning_log.csv").to_csv(TAB / "cleaning_log.csv", index=False)


# ---------------------------------------------------------------- Plotly dashboard
def dashboard(sig, esi, sens, trend):
    font = dict(family="Segoe UI, Arial, sans-serif", size=13, color=TEXT)
    layout = dict(template="plotly_white", font=font, margin=dict(l=60, r=30, t=110, b=50),
                  hoverlabel=dict(bgcolor="white", font_size=12))
    parts = []

    # KPIs
    cl = pd.read_csv(OUT / "cleaning_log.csv")
    n_cases = int(sig.N.max())
    n_glp1 = int(sig[sig.drug == "GLP-1 RA (class)"].n_drug.max())
    n_sig = int(clinical(sig[sig.drug != "GLP-1 RA (class)"]).shape[0])
    kpi = (f"<div class='kpis'><div><b>{n_cases:,}</b><span>deduplicated cases analysed</span></div>"
           f"<div><b>{n_glp1:,}</b><span>cases with a GLP-1 RA as suspect drug</span></div>"
           f"<div><b>{n_sig:,}</b><span>drug-event signals (2 of 3 methods, non-noise)</span></div>"
           f"<div><b>{int(cl.iloc[0].rows_before):,}</b><span>raw DEMO rows before cleaning</span></div></div>")

    # 1. signal explorer: dropdown per drug, bar of top 25
    f1 = go.Figure()
    for i, drug in enumerate(DRUG_ORDER):
        d = clinical(sig[sig.drug == drug]).nlargest(25, "a").iloc[::-1]
        f1.add_bar(y=d.pt, x=d.a, orientation="h", marker_color=SIGNAL, visible=(i == 0),
                   customdata=np.c_[d.ror, d.ror_lci, d.ror_uci, d.prr, d.ic025],
                   hovertemplate="<b>%{y}</b><br>cases a=%{x}<br>ROR %{customdata[0]:.2f} "
                                 "(%{customdata[1]:.2f}-%{customdata[2]:.2f})<br>PRR "
                                 "%{customdata[3]:.2f}<br>IC025 %{customdata[4]:.2f}<extra></extra>",
                   name=NICE[drug])
    f1.update_layout(**layout, height=720, title=dict(text="Top 25 signals by case count (choose a drug)", y=0.98),
                     xaxis_title="Cases (a)",
                     updatemenus=[dict(x=0, xanchor="left", y=1.13, yanchor="bottom", buttons=[
                         dict(label=NICE[d], method="update",
                              args=[{"visible": [j == i for j in range(len(DRUG_ORDER))]}])
                         for i, d in enumerate(DRUG_ORDER)])])
    parts.append(f1)

    # 2. volcano with dropdown
    f2 = go.Figure()
    s = sig[~sig.is_noise.astype(bool)].copy()
    s["x"] = np.log2(s.ror)
    s["y"] = s.neg_log10_p.clip(lower=0.01)
    for i, drug in enumerate(DRUG_ORDER):
        d = s[s.drug == drug]
        for flag, col, nm in [(False, MUTED, "Not a signal"), (True, SIGNAL, "Signal")]:
            dd = d[d.signal == flag]
            f2.add_scatter(x=dd.x, y=dd.y, mode="markers", visible=(i == 0), name=nm,
                           marker=dict(color=col, size=np.clip(3 + 1.2 * dd.a ** 0.33, 3, 28),
                                       line=dict(color="white", width=1), opacity=0.7),
                           text=dd.pt, customdata=np.c_[dd.a, dd.ror],
                           hovertemplate="<b>%{text}</b><br>a=%{customdata[0]}<br>ROR "
                                         "%{customdata[1]:.2f}<extra></extra>")
    vis = lambda i: [j // 2 == i for j in range(2 * len(DRUG_ORDER))]  # noqa: E731
    f2.update_layout(**layout, height=600, title=dict(text="Volcano: log2 ROR vs -log10 p (size = cases)", y=0.98),
                     xaxis_title="log2 ROR", yaxis=dict(title="-log10 p (log scale)", type="log"),
                     updatemenus=[dict(x=0, xanchor="left", y=1.13, yanchor="bottom", buttons=[
                         dict(label=NICE[d], method="update", args=[{"visible": vis(i)}])
                         for i, d in enumerate(DRUG_ORDER)])])
    parts.append(f2)

    # 3. ESI heatmap of ROR (log scale colour, diverging around 1)
    g = esi[esi.level == "ESI group"]
    hm = g.pivot_table(index="term", columns="drug", values="ror").reindex(columns=DRUG_ORDER)
    am = g.pivot_table(index="term", columns="drug", values="a").reindex(columns=DRUG_ORDER)
    sg = g.pivot_table(index="term", columns="drug", values="signal", aggfunc="first").reindex(columns=DRUG_ORDER)
    txt = [[("" if pd.isna(v) else f"{v:.1f}{'*' if s_ is True else ''}") for v, s_ in zip(rv, rs)]
           for rv, rs in zip(hm.values, sg.values)]
    z = np.log2(hm.values.astype(float))
    lim = np.nanmax(np.abs(z)) if np.isfinite(z).any() else 1
    f3 = go.Figure(go.Heatmap(
        z=z, x=[NICE[d] for d in DRUG_ORDER], y=hm.index, text=txt, texttemplate="%{text}",
        customdata=am.values, zmin=-lim, zmax=lim, xgap=2, ygap=2,
        colorscale=[[0, "#257de0"], [0.5, "#f0f0f0"], [1, "#ec4647"]],
        colorbar=dict(title="log2 ROR"),
        hovertemplate="%{y}<br>%{x}<br>ROR %{text}<br>cases a=%{customdata}<extra></extra>"))
    f3.update_layout(**layout, height=560, title="Events of special interest: ROR by drug "
                     "(* = signal by 2 of 3 methods)")
    parts.append(f3)

    # 4. trend
    f4 = go.Figure()
    for i, ((drug, term), d) in enumerate(trend[trend.source == "esi_class"].groupby(["drug", "term"], sort=False)):
        f4.add_scatter(x=d.quarter, y=d.pct_of_drug_cases, mode="lines+markers", name=term,
                       line=dict(width=2, color=SERIES[i % 8]), visible=True if i < 4 else "legendonly",
                       hovertemplate=f"{term}<br>%{{x}}: %{{y:.2f}}% of GLP-1 cases<extra></extra>")
    f4.update_layout(**layout, height=520, hovermode="x unified",
                     title="ESI share of GLP-1 RA cases by FDA receipt quarter (click legend to toggle)",
                     yaxis_title="% of GLP-1 RA cases")
    parts.append(f4)

    # 5. sensitivity
    cols = ["exclude_lawyer", "us_only", "hcp_only", "active_comparator"]
    p = sens.pivot_table(index="drug", columns="analysis", values="pct_retained").reindex(
        DRUG_ORDER + ["ESI groups (all drugs)"])
    f5 = go.Figure()
    for i, c in enumerate(cols):
        f5.add_bar(x=[NICE.get(r, r) for r in p.index], y=p[c], name=c.replace("_", " "),
                   marker_color=SERIES[i],
                   hovertemplate="%{x}<br>%{y:.1f}% retained<extra>" + c + "</extra>")
    f5.update_layout(**layout, height=480, barmode="group", bargap=0.25, bargroupgap=0.05,
                     title="Share of signals retained in each sensitivity analysis",
                     yaxis=dict(title="% retained", range=[0, 105]))
    parts.append(f5)

    html = ["<!DOCTYPE html><html><head><meta charset='utf-8'><title>FAERS GLP-1 RA signal "
            "detection dashboard</title><style>body{font-family:Segoe UI,Arial,sans-serif;"
            "max-width:1200px;margin:24px auto;color:#191919;padding:0 16px}h1{font-size:24px;"
            "margin-bottom:4px}p.note{color:#666;font-size:13px}.kpis{display:flex;flex-wrap:wrap;gap:16px;"
            "margin:16px 0}.kpis div{flex:1 1 200px;border:1px solid #e6e6e6;border-radius:8px;"
            "padding:12px}.kpis b{display:block;font-size:26px}.kpis span{color:#666;"
            "font-size:13px}</style></head><body>",
            "<h1>GLP-1 receptor agonists: FAERS disproportionality dashboard</h1>",
            "<p class='note'>FDA Adverse Event Reporting System, 2023 Q1 to 2026 Q3. Case-level "
            "counts after deduplication and removal of FDA-deleted cases. A signal means "
            "disproportionate reporting, not a causal effect. Tirzepatide is a GIP/GLP-1 dual "
            "agonist.</p>", kpi]
    for i, f in enumerate(parts):
        html.append(f.to_html(full_html=False, include_plotlyjs=(i == 0),
                              config={"displaylogo": False}))
    html.append("</body></html>")
    (OUT / "dashboard.html").write_text("\n".join(html), encoding="utf-8")


def main():
    for d in (FIG, TAB):
        d.mkdir(parents=True, exist_ok=True)
    sig, esi, sens, sens_esi, trend = load()
    fig_top20(sig)
    fig_volcano(sig)
    fig_forest(esi)
    fig_trend(trend)
    fig_sensitivity(sens)
    tableau(sig, esi, sens, sens_esi, trend)
    dashboard(sig, esi, sens, trend)
    print("figures:", sorted(p.name for p in FIG.glob("*.png")))
    print("dashboard:", OUT / "dashboard.html")


if __name__ == "__main__":
    main()
