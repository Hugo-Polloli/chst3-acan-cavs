"""Reproduce all CHST3 -> ACAN CAVS genetic, proteomic, and single-cell statistics and Figure 1.

Run from release/:
    uv run python scripts/reproduce_all.py
"""

from pathlib import Path
import math
import subprocess
import sys
import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parent.parent
DATA_DIR = ROOT / "data"


def main() -> None:
    gen = pd.read_csv(DATA_DIR / "chst3_acan_genetics.csv")
    hub = pd.read_csv(DATA_DIR / "chst3_proteome_hub.csv")
    sc = pd.read_csv(DATA_DIR / "cavs_chst3_sc_summary.csv")

    print("=== 1. CHST3 -> ACAN Mirror-Image Trans-pQTL Verification (FinnGen R12 I9_CAVS_OPERATED) ===")
    s1_fg = gen.loc[gen["role"] == "trans_pQTL_signal1_CAVS_FG12"].iloc[0]
    s1_ac = gen.loc[gen["role"] == "trans_pQTL_signal1_ACAN"].iloc[0]
    s1_eq = gen.loc[gen["role"] == "trans_pQTL_signal1_eQTL_GENCORD"].iloc[0]
    w1 = s1_fg["beta"] / s1_ac["beta"]

    s2_fg = gen.loc[gen["role"] == "trans_pQTL_signal2_CAVS_FG12"].iloc[0]
    s2_ac = gen.loc[gen["role"] == "trans_pQTL_signal2_ACAN"].iloc[0]
    s2_eq = gen.loc[gen["role"] == "trans_pQTL_signal2_eQTL_GTEx"].iloc[0]
    w2 = s2_fg["beta"] / s2_ac["beta"]

    print(f"  Signal 1 ({s1_fg['rsid']}): CHST3 eQTL={s1_eq['beta']:+.4f}, plasma ACAN={s1_ac['beta']:+.4f}, "
          f"FG12 CAVS={s1_fg['beta']:+.4f} (p={s1_fg['p_value']:.2e}) -> Wald={w1:+.3f}")
    print(f"  Signal 2 ({s2_fg['rsid']}): CHST3 eQTL={s2_eq['beta']:+.4f}, plasma ACAN={s2_ac['beta']:+.4f}, "
          f"FG12 CAVS={s2_fg['beta']:+.4f} (p={s2_fg['p_value']:.3f}) -> Wald={w2:+.3f}")
    assert s1_eq["beta"] < 0 and s1_ac["beta"] > 0 and s1_fg["beta"] > 0, "Signal 1 sign mismatch"
    assert s2_eq["beta"] > 0 and s2_ac["beta"] < 0 and s2_fg["beta"] < 0, "Signal 2 sign mismatch"
    assert w1 > 0 and w2 > 0, "Both CHST3 trans-ACAN Wald ratios must be positive"

    print("\n=== 2. Opposite-Sign cis-ACAN 4-SNP IVW MR (15q26.1 -> FinnGen R12 I9_CAVS_OPERATED) ===")
    cis_fg = gen[gen["role"].str.startswith("cis_pQTL_IV") & gen["role"].str.endswith("_FG12")].sort_values("role")
    cis_pq = gen[gen["role"].str.startswith("cis_pQTL_IV") & gen["role"].str.endswith("_pQTL")].sort_values("role")
    b_out = cis_fg["beta"].to_numpy()
    se_out = cis_fg["se"].to_numpy()
    b_exp = cis_pq["beta"].to_numpy()

    ivw_b = float(np.sum((b_out * b_exp) / (se_out ** 2)) / np.sum((b_exp ** 2) / (se_out ** 2)))
    ivw_se = float(math.sqrt(1.0 / np.sum((b_exp ** 2) / (se_out ** 2))))
    ivw_z = ivw_b / ivw_se
    ivw_p = math.erfc(abs(ivw_z) / math.sqrt(2.0))
    lead_w = float(b_out[0] / b_exp[0])

    print(f"  Lead IV ({cis_fg.iloc[0]['rsid']}): Wald={lead_w:+.3f} (FG12 p={cis_fg.iloc[0]['p_value']:.4f})")
    print(f"  4-SNP IVW MR: beta={ivw_b:+.4f}, SE={ivw_se:.4f}, Z={ivw_z:+.2f}, P={ivw_p:.4f}")
    assert ivw_b < 0 and lead_w < 0, "cis-ACAN must have negative sign (opposite to CHST3 trans-ACAN)"
    assert abs(ivw_b - (-0.9345)) < 0.005, f"Unexpected cis-ACAN IVW beta: {ivw_b}"

    print("\n=== 3. Non-Overlapping Cohort Separation & Lumbar Disc Twin Check ===")
    sm25 = gen.loc[gen["role"] == "lead_CAVS_Small2025"].iloc[0]
    disc = gen.loc[gen["role"] == "twin_LumbarDisc_M51"].iloc[0]
    print(f"  Small 2025 ({sm25['rsid']}): beta={sm25['beta']:+.4f}, p={sm25['p_value']:.1e} (N_cases={int(sm25['n_cases'])}, reported separately from FG12)")
    print(f"  Lumbar Disc M51 ({disc['rsid']}): beta={disc['beta']:+.4f}, p={disc['p_value']:.1e}, H4={disc['coloc_h4_cavs']:.3f}")
    assert disc["coloc_h4_cavs"] >= 0.98

    print("\n=== 4. 100% CSPG-Specific Proteome Hub at 10q22.1 ===")
    assert len(hub) == 4 and set(hub["protein"]) == {"ACAN", "NCAN", "SPOCK2"}
    for _, row in hub.iterrows():
        print(f"  {row['protein']:6s} ({row['platform']:18s}, {row['rsid']}): beta={row['beta']:+.4f}, p=1e{int(row['p_exponent'])}")

    print("\n=== 5. Human Valve Single-Cell & Bulk Summary ===")
    chst3_sc = sc.loc[sc["gene"] == "CHST3"].iloc[0]
    has1_sc = sc.loc[sc["gene"] == "HAS1"].iloc[0]
    acan_sc = sc.loc[sc["gene"] == "ACAN"].iloc[0]
    print(f"  CHST3 osteoVIC vs qVIC: log2FC={chst3_sc['g306_osteo_vs_qVIC_log2fc']:+.3f} (padj={chst3_sc['g306_osteo_vs_qVIC_padj']})")
    print(f"  HAS1  osteoVIC vs qVIC: log2FC={has1_sc['g306_osteo_vs_qVIC_log2fc']:+.3f} (padj={has1_sc['g306_osteo_vs_qVIC_padj']})")
    print(f"  ACAN  AS vs AI bulk   : log2FC={acan_sc['b153_AS_vs_AI_log2fc']:+.3f} (padj<{acan_sc['b153_AS_vs_AI_padj']*2:.0e})")
    assert chst3_sc["g306_osteo_vs_qVIC_padj"] < 0.01
    assert has1_sc["coexpr_with_CHST3_g306_allVIC_p"] < 1e-10

    print("\n=== 6. Regenerating Figure 1 ===")
    subprocess.run([sys.executable, str(ROOT / "scripts" / "make_figure1.py")], check=True)
    fig_path = ROOT / "figures" / "figure1_chst3_acan_cavs.png"
    assert fig_path.exists() and fig_path.stat().st_size > 50_000
    print(f"\nALL CHECKS PASSED. Figure verified at {fig_path.name} ({fig_path.stat().st_size:,} bytes).")


if __name__ == "__main__":
    main()
