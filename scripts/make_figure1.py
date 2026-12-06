"""Generate Figure 1: CHST3 -> ACAN sulfation-retention shedding axis in CAVS.

Run from release/:
    uv run python scripts/make_figure1.py
"""

from pathlib import Path
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.patches as patches
import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parent.parent
DATA_DIR = ROOT / "data"
FIG_OUT = ROOT / "figures" / "figure1_chst3_acan_cavs.png"

# Colorblind-safe Okabe-Ito palette
C_BLUE = "#0072B2"
C_VERMILION = "#D55E00"
C_TEAL = "#009E73"
C_ORANGE = "#E69F00"
C_PURPLE = "#CC79A7"
C_GRAY = "#555555"
C_LIGHT = "#F5F7FA"


def main() -> None:
    gen = pd.read_csv(DATA_DIR / "chst3_acan_genetics.csv")
    hub = pd.read_csv(DATA_DIR / "chst3_proteome_hub.csv")
    sc = pd.read_csv(DATA_DIR / "cavs_chst3_sc_summary.csv")

    plt.rcParams.update({
        "font.family": "sans-serif",
        "font.sans-serif": ["Arial", "DejaVu Sans"],
        "font.size": 8.5,
        "axes.titlesize": 9.5,
        "axes.titleweight": "bold",
        "axes.labelsize": 8.5,
        "xtick.labelsize": 8.0,
        "ytick.labelsize": 8.0,
        "axes.spines.top": False,
        "axes.spines.right": False,
    })

    fig = plt.figure(figsize=(15.6, 5.4), dpi=300, facecolor="white")
    gs = fig.add_gridspec(1, 3, width_ratios=[1.12, 1.18, 1.05], wspace=0.46,
                          left=0.145, right=0.985, top=0.86, bottom=0.14)

    # =========================================================================
    # PANEL A: Mirror-image CHST3 trans-ACAN vs opposite-sign cis-ACAN
    # =========================================================================
    ax_a = fig.add_subplot(gs[0, 0])

    # Extract exact Wald ratios from CSV
    s1_cavs = gen.loc[gen["role"] == "trans_pQTL_signal1_CAVS_FG12"].iloc[0]
    s1_acan = gen.loc[gen["role"] == "trans_pQTL_signal1_ACAN"].iloc[0]
    s2_cavs = gen.loc[gen["role"] == "trans_pQTL_signal2_CAVS_FG12"].iloc[0]
    s2_acan = gen.loc[gen["role"] == "trans_pQTL_signal2_ACAN"].iloc[0]

    w1 = s1_cavs["beta"] / s1_acan["beta"]
    w1_se = s1_cavs["se"] / abs(s1_acan["beta"])
    w2 = s2_cavs["beta"] / s2_acan["beta"]
    w2_se = s2_cavs["se"] / abs(s2_acan["beta"])

    # cis-ACAN lead and 4-SNP IVW
    cis_fg = gen[gen["role"].str.startswith("cis_pQTL_IV") & gen["role"].str.endswith("_FG12")].sort_values("role")
    cis_pq = gen[gen["role"].str.startswith("cis_pQTL_IV") & gen["role"].str.endswith("_pQTL")].sort_values("role")
    b_out = cis_fg["beta"].to_numpy()
    se_out = cis_fg["se"].to_numpy()
    b_exp = cis_pq["beta"].to_numpy()

    lead_w = b_out[0] / b_exp[0]
    lead_se = se_out[0] / abs(b_exp[0])
    ivw_num = np.sum((b_out * b_exp) / (se_out ** 2))
    ivw_den = np.sum((b_exp ** 2) / (se_out ** 2))
    ivw_b = ivw_num / ivw_den
    ivw_se = np.sqrt(1.0 / ivw_den)

    labels_a = [
        "CHST3 Signal 1 (rs5786059)\nCHST3 down -> ACAN +0.123\nCAVS FG12 p=1.7e-5",
        "CHST3 Signal 2 (rs61852248)\nCHST3 up -> ACAN -0.068\nCAVS FG12 p=0.11 (concordant)",
        "cis-ACAN 4-SNP IVW (15q26)\nTotal ACAN production\nFG12 IVW P=0.053",
        "cis-ACAN Lead (rs56018342)\nACAN -0.030 -> CAVS +0.062\nFG12 p=2.4e-3",
    ]
    vals_a = [w1, w2, ivw_b, lead_w]
    errs_a = [1.96 * w1_se, 1.96 * w2_se, 1.96 * ivw_se, 1.96 * lead_se]
    cols_a = [C_VERMILION, C_VERMILION, C_BLUE, C_BLUE]
    y_pos = np.arange(len(labels_a))[::-1]

    ax_a.axvline(0, color="#222222", linestyle="--", linewidth=0.9, zorder=1)
    ax_a.axhspan(-0.5, 1.5, color="#EEF5FC", alpha=0.65, zorder=0)
    ax_a.axhspan(1.5, 3.5, color="#FDF2EC", alpha=0.65, zorder=0)

    for y, v, e, c in zip(y_pos, vals_a, errs_a, cols_a):
        ax_a.errorbar(v, y, xerr=e, fmt="o", color=c, ecolor=c,
                      elinewidth=1.8, capsize=3.5, markersize=6.5, zorder=3)
        offset = 0.14 if v >= 0 else -0.14
        ha = "left" if v >= 0 else "right"
        ax_a.text(v + offset, y + 0.22, f"{v:+.2f}", color=c, fontweight="bold",
                  fontsize=8.0, ha=ha, va="bottom")

    ax_a.set_yticks(y_pos)
    ax_a.set_yticklabels(labels_a, fontsize=7.5)
    ax_a.set_xlim(-3.7, 2.3)
    ax_a.set_ylim(-0.55, 3.65)
    ax_a.set_xlabel("FinnGen R12 CAVS log(OR) per SD plasma ACAN (95% CI)")
    ax_a.set_title("A. Opposite-sign shedding vs production proof", loc="left", pad=8)

    # Subtle twin annotation
    ax_a.text(
        0.98, 0.04,
        "CHST3 lead rs1245518:\nCAVS Small2025 p=1e-18 (b=+0.068)\nLumbar Disc M51 H4=0.985 (b=+0.067)\nCAD / Lipids / BP / Mitral / BAV H4=0",
        transform=ax_a.transAxes, fontsize=7.0, ha="right", va="bottom",
        bbox=dict(boxstyle="round,pad=0.35", facecolor="white", edgecolor="#CCCCCC", alpha=0.95)
    )

    # =========================================================================
    # PANEL B: 100% CSPG-specific proteome hub + mechanistic schematic
    # =========================================================================
    gs_b = gs[0, 1].subgridspec(2, 1, height_ratios=[1.05, 1.15], hspace=0.45)
    ax_b1 = fig.add_subplot(gs_b[0, 0])
    ax_b2 = fig.add_subplot(gs_b[1, 0])

    hub_plot = hub.copy()
    hub_plot["neglog10p"] = -hub_plot["p_exponent"]
    hub_plot["label"] = [
        "ACAN (Signal 1, Olink)",
        "ACAN (Signal 2, Olink)",
        "NCAN (Olink, PIP=0.995)",
        "SPOCK2 (SomaScan)",
    ]
    hub_cols = [C_VERMILION, C_ORANGE, C_TEAL, C_PURPLE]
    y_h = np.arange(len(hub_plot))[::-1]

    bars = ax_b1.barh(y_h, hub_plot["neglog10p"], color=hub_cols, height=0.62, edgecolor="none")
    ax_b1.set_yticks(y_h)
    ax_b1.set_yticklabels(hub_plot["label"], fontsize=7.6)
    ax_b1.set_xlabel("-log10(p) at 10q22.1 CHST3 locus")
    ax_b1.set_xlim(0, 195)
    ax_b1.set_title("B. 100% CSPG-specific plasma proteome hub", loc="left", pad=7)

    for bar, (_, row) in zip(bars, hub_plot.iterrows()):
        w = bar.get_width()
        ax_b1.text(w + 3.5, bar.get_y() + bar.get_height() / 2,
                   f"b={row['beta']:+.3f} (1e{int(row['p_exponent'])})",
                   va="center", ha="left", fontsize=7.2, color="#222222")

    # Schematic in ax_b2
    ax_b2.set_xlim(-0.25, 10.25)
    ax_b2.set_ylim(0, 4.4)
    ax_b2.axis("off")

    boxes = [
        (0.05, 2.55, 2.95, 1.48, "#FDF2EC", C_VERMILION,
         "CHST3 down\n(rs5786059 / Omani SED)\nLow C6-O-sulfation"),
        (3.52, 2.55, 2.96, 1.48, "#FFF7E6", C_ORANGE,
         "Matrix ACAN\ndestabilization\nADAMTS5 cleavage"),
        (7.00, 2.55, 2.95, 1.48, "#EEF5FC", C_BLUE,
         "Shed plasma ACAN (+)\nSpongiosa depletion\nCAVS + Disc M51"),
    ]
    for x, y, w, h, fc, ec, txt in boxes:
        rect = patches.FancyBboxPatch((x, y), w, h, boxstyle="round,pad=0.10",
                                      facecolor=fc, edgecolor=ec, linewidth=1.2)
        ax_b2.add_patch(rect)
        ax_b2.text(x + w / 2, y + h / 2, txt, ha="center", va="center",
                   fontsize=6.6, fontweight="bold", color="#222222")

    ax_b2.annotate("", xy=(3.46, 3.29), xytext=(3.05, 3.29),
                   arrowprops=dict(arrowstyle="->", color="#333333", lw=1.4))
    ax_b2.annotate("", xy=(6.94, 3.29), xytext=(6.54, 3.29),
                   arrowprops=dict(arrowstyle="->", color="#333333", lw=1.4))

    # Therapeutic stratification callout
    strat = patches.FancyBboxPatch((0.25, 0.20), 9.50, 1.50, boxstyle="round,pad=0.10",
                                   facecolor="#EAF7F2", edgecolor=C_TEAL, linewidth=1.2)
    ax_b2.add_patch(strat)
    ax_b2.text(
        5.0, 0.95,
        "Testable Therapeutic Stratification Hypothesis\n"
        "Anti-ADAMTS5 (M6495 / GLPG1972) inhibits aggrecan cleavage\n"
        "Predicted maximal benefit in CHST3 low-sulfation carriers (rs5786059)",
        ha="center", va="center", fontsize=6.7, color="#114433", fontweight="bold"
    )
    ax_b2.annotate("", xy=(5.00, 2.48), xytext=(5.00, 1.76),
                   arrowprops=dict(arrowstyle="-|>", color=C_TEAL, lw=1.5, ls="--"))

    # =========================================================================
    # PANEL C: Human valve single-cell (osteoVIC) & bulk (AS vs AI) induction
    # =========================================================================
    ax_c = fig.add_subplot(gs[0, 2])

    genes_c = ["CHST3", "HAS1", "ACAN", "ADAMTS5", "VCAN"]
    sc_sub = sc.set_index("gene").loc[genes_c]

    y_c = np.arange(len(genes_c))[::-1]
    h = 0.34

    osteo_fc = sc_sub["g306_osteo_vs_qVIC_log2fc"].to_numpy()
    osteo_padj = sc_sub["g306_osteo_vs_qVIC_padj"].to_numpy()
    as_ai_fc = sc_sub["b153_AS_vs_AI_log2fc"].to_numpy()
    as_ai_padj = sc_sub["b153_AS_vs_AI_padj"].to_numpy()

    b1 = ax_c.barh(y_c + h / 2, osteo_fc, height=h, color=C_TEAL, label="osteoVIC vs qVIC (GSE306288 scRNA)")
    b2 = ax_c.barh(y_c - h / 2, as_ai_fc, height=h, color=C_BLUE, label="Calcific AS vs AI (GSE153555 bulk)")
    ax_c.axvline(0, color="#222222", linewidth=0.9)

    for bar, padj in zip(b1, osteo_padj):
        w = bar.get_width()
        star = "***" if padj < 0.001 else ("**" if padj < 0.01 else ("*" if padj < 0.05 else ""))
        if star:
            x_txt = w + 0.08 if w >= 0 else w - 0.08
            ha = "left" if w >= 0 else "right"
            ax_c.text(x_txt, bar.get_y() + bar.get_height() / 2, star,
                      va="center", ha=ha, fontsize=8.5, fontweight="bold", color=C_TEAL)

    for bar, padj in zip(b2, as_ai_padj):
        w = bar.get_width()
        star = "***" if padj < 0.001 else ("**" if padj < 0.01 else ("*" if padj < 0.05 else ""))
        if star:
            x_txt = w + 0.08 if w >= 0 else w - 0.08
            ha = "left" if w >= 0 else "right"
            ax_c.text(x_txt, bar.get_y() + bar.get_height() / 2, star,
                      va="center", ha=ha, fontsize=8.5, fontweight="bold", color=C_BLUE)

    ax_c.set_yticks(y_c)
    ax_c.set_yticklabels(genes_c, fontweight="bold", fontsize=8.5)
    ax_c.set_xlim(-0.85, 3.85)
    ax_c.set_xlabel("log2 Fold Change")
    ax_c.set_title("C. Human valve single-cell & calcific-specific DE", loc="left", pad=8)
    ax_c.legend(loc="lower right", frameon=True, facecolor="white", edgecolor="#CCCCCC", fontsize=7.0)

    ax_c.text(
        0.98, 0.98,
        "Cell-autonomous VIC co-expression:\nCHST3+HAS1: r=+0.036 (p=6.1e-12, g306)\nCHST3+HAS1: r=+0.050 (p=1.1e-14, g220)\nCHST3+ACAN: r=+0.025 (p=1.3e-4, g220)",
        transform=ax_c.transAxes, fontsize=6.4, ha="right", va="top",
        bbox=dict(boxstyle="round,pad=0.30", facecolor="#F8FAFC", edgecolor="#CCCCCC", alpha=0.95)
    )

    fig.suptitle(
        "CHST3 (Chondroitin 6-O-Sulfotransferase) -> ACAN (Aggrecan) Sulfation-Retention Axis in Calcific Aortic Valve Stenosis",
        fontsize=11.0, fontweight="bold", y=0.965, color="#111111"
    )

    FIG_OUT.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(FIG_OUT, dpi=300)
    plt.close(fig)
    print(f"Saved {FIG_OUT}")


if __name__ == "__main__":
    main()
