"""Standalone zero-dependency verification suite for AS-019:
The Gaia DR4 P = 0.2000 d Eclipsing-Binary Pipeline Wall, Two-Way Aliasing,
Outer-Orbit LTTE Shifts, and Inverted-Hierarchy Sub-Rucinski Multiples.

Uses Python standard library ONLY (no third-party packages required).
"""
from __future__ import annotations

import csv
import hashlib
import json
import math
import statistics
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parent
DATA = ROOT / "data"
FIGS = ROOT / "figures"

FORBIDDEN_SUBSTRINGS = [
    "\u2014", "AstroCore", "AstroGuard", "GPUceratops", "Shovel", "Cast 2",
    "C:\\Users\\", "H:\\Projects\\", "H:/Projects/",
]


def load_csv(name: str) -> list[dict[str, str]]:
    with (DATA / name).open("r", encoding="utf-8", newline="") as fh:
        return list(csv.DictReader(fh))


def fval(row: dict[str, str], key: str) -> float:
    s = (row.get(key) or "").strip()
    if not s or s.lower() == "nan":
        return float("nan")
    return float(s)


def check(results: list[tuple[str, bool, str]], name: str, cond: bool, detail: str) -> None:
    results.append((name, bool(cond), detail))


def main() -> int:
    results: list[tuple[str, bool, str]] = []

    # 1. Core bundle files & PNG headers
    req_files = [
        DATA / "as019_summary.json",
        DATA / "dr4_sub022d_period_histogram_11554.csv",
        DATA / "dr4_veb_sub022d_roche_clean_census.csv",
        DATA / "dr4_sub022d_37_hierarchical_triples.csv",
        DATA / "dr4_sub022d_vs_ctrl_wide_cpm_tertiaries.csv",
        DATA / "dr4_sub022d_priority_69_multiarchive_vetted.csv",
        FIGS / "fig1_as019_cutoff_wall_and_2to1_roche_proof.png",
        FIGS / "fig2_as019_ltte_triples_and_inverted_hierarchy.png",
        ROOT / "SHA256SUMS.txt",
        ROOT / "README.md",
        ROOT / "CITATION.cff",
        ROOT / "LICENSE",
    ]
    missing = [str(p.relative_to(ROOT)) for p in req_files if not p.exists()]
    png_ok = all((FIGS / fn).read_bytes()[:8] == b"\x89PNG\r\n\x1a\n" for fn in [
        "fig1_as019_cutoff_wall_and_2to1_roche_proof.png",
        "fig2_as019_ltte_triples_and_inverted_hierarchy.png",
    ])
    check(results, "01_bundle_files_and_png_headers", (not missing) and png_ok, f"missing={len(missing)}, png_ok={png_ok}")

    # 2. SHA-256 manifest integrity
    sha_lines = [ln.strip() for ln in (ROOT / "SHA256SUMS.txt").read_text(encoding="utf-8").splitlines() if ln.strip()]
    sha_bad = []
    for ln in sha_lines:
        expected, rel = ln.split(None, 1)
        target = ROOT / rel.strip()
        if not target.exists():
            sha_bad.append(f"MISSING:{rel}")
            continue
        actual = hashlib.sha256(target.read_bytes()).hexdigest()
        if actual != expected:
            sha_bad.append(f"MISMATCH:{rel}")
    check(results, "02_sha256_manifest_integrity", len(sha_lines) >= 10 and not sha_bad, f"verified={len(sha_lines)}, bad={len(sha_bad)}")

    # 3. Public editorial hygiene (zero em-dashes, zero internal codenames, zero local paths)
    hygiene_hits = []
    for p in [ROOT / "README.md", ROOT / "CITATION.cff", DATA / "as019_summary.json"]:
        txt = p.read_text(encoding="utf-8")
        for bad in FORBIDDEN_SUBSTRINGS:
            if bad in txt:
                hygiene_hits.append(f"{p.name}:{bad}")
    check(results, "03_public_editorial_hygiene", not hygiene_hits, f"hits={hygiene_hits}")

    summary = json.loads((DATA / "as019_summary.json").read_text(encoding="utf-8"))
    hist = load_csv("dr4_sub022d_period_histogram_11554.csv")
    clean = load_csv("dr4_veb_sub022d_roche_clean_census.csv")
    triples = load_csv("dr4_sub022d_37_hierarchical_triples.csv")
    cpm = load_csv("dr4_sub022d_vs_ctrl_wide_cpm_tertiaries.csv")
    vet69 = load_csv("dr4_sub022d_priority_69_multiarchive_vetted.csv")

    # 4. Exact 11,554 histogram sum and hard P = 0.2000 d zero-star wall
    tot_h = sum(int(r["n_total"]) for r in hist)
    below_020 = sum(int(r["n_total"]) for r in hist if float(r["p_hi_d"]) <= 0.20001)
    n11_h = sum(int(r["n_match_1_1"]) for r in hist)
    n21_h = sum(int(r["n_alias_2_1"]) for r in hist)
    check(
        results, "04_hard_02000d_wall_and_11554_sum",
        tot_h == 11554 and below_020 == 0 and n11_h == 4042 and n21_h == 1126 and summary["census"]["rows_below_02000d"] == 0,
        f"tot={tot_h}, below_0.20d={below_020}, 1:1={n11_h}, 2:1={n21_h}",
    )

    # 5. Asymmetric 2:1 half-period alias rate (1,126 vs 0 reverse 1:2 flips = 18.78% of 5,997 DR3 matches)
    pct_21 = 100.0 * summary["census"]["alias_2_1_rows"] / summary["census"]["dr3_matched_rows"]
    check(
        results, "05_asymmetric_2to1_alias_rate",
        summary["census"]["dr3_matched_rows"] == 5997 and summary["census"]["alias_2_1_rows"] == 1126
        and summary["census"]["alias_1_2_rows"] == 0 and abs(pct_21 - 18.78) < 0.02,
        f"2:1={summary['census']['alias_2_1_rows']}/5997 ({pct_21:.2f}%), 1:2={summary['census']['alias_1_2_rows']}",
    )

    # 6. Independent Eggleton Roche proof recomputed directly from clean CSV (2,096 rows)
    c11_r = [fval(r, "R_over_Rroche") for r in clean if r["dr3_class"] == "MATCH_1_1" and not math.isnan(fval(r, "R_over_Rroche"))]
    c21_r = [fval(r, "R_over_Rroche") for r in clean if r["dr3_class"] == "ALIAS_2_1" and not math.isnan(fval(r, "R_over_Rroche"))]
    c21_2p = [fval(r, "R_over_Rroche_2P") for r in clean if r["dr3_class"] == "ALIAS_2_1" and not math.isnan(fval(r, "R_over_Rroche_2P"))]
    med11, med21, med21_2p = statistics.median(c11_r), statistics.median(c21_r), statistics.median(c21_2p)
    ov11 = sum(1 for x in c11_r if x > 1.35)
    ov21 = sum(1 for x in c21_r if x > 1.35)
    ov21_2p = sum(1 for x in c21_2p if x > 1.35)
    check(
        results, "06_eggleton_roche_2to1_proof",
        len(clean) == 2096 and len(c11_r) == 955 and len(c21_r) == 109
        and abs(med11 - 0.8135) < 0.002 and abs(med21 - 1.5442) < 0.002 and abs(med21_2p - 0.9728) < 0.002
        and ov11 == 17 and ov21 == 69 and ov21_2p == 5,
        f"med 1:1={med11:.4f} ({ov11}/955>1.35), 2:1={med21:.4f} ({ov21}/109>1.35) -> 2P={med21_2p:.4f} ({ov21_2p}/109>1.35)",
    )

    # 7. Overall Roche overflow contamination across all 2,096 parallax-clean stars
    all_r = [fval(r, "R_over_Rroche") for r in clean if not math.isnan(fval(r, "R_over_Rroche"))]
    gt135 = sum(1 for x in all_r if x > 1.35)
    gt140 = sum(1 for x in all_r if x > 1.40)
    check(
        results, "07_all_clean_roche_overflow_contamination",
        gt135 == 348 and gt140 == 320 and max(all_r) > 7.8,
        f">1.35={gt135}/2096 ({100*gt135/2096:.2f}%), >1.40={gt140}/2096, max={max(all_r):.2f}",
    )

    # 8. Eclipse depth-ratio separation on 1:1 vs 2:1 matches
    d11 = [fval(r, "depth_ratio") for r in clean if r["dr3_class"] == "MATCH_1_1" and not math.isnan(fval(r, "depth_ratio"))]
    d21 = [fval(r, "depth_ratio") for r in clean if r["dr3_class"] == "ALIAS_2_1" and not math.isnan(fval(r, "depth_ratio"))]
    check(
        results, "08_depth_ratio_separation_1to1_vs_2to1",
        statistics.median(d11) > 0.85 and statistics.median(d21) < 0.35
        and abs(summary["roche_and_depth_proof"]["depth_ratio_1_1_median"] - 0.8727) < 0.002
        and abs(summary["roche_and_depth_proof"]["depth_ratio_2_1_median"] - 0.2927) < 0.002,
        f"clean med d_sec/d_pri: 1:1={statistics.median(d11):.3f} vs 2:1={statistics.median(d21):.3f}; full 0.8727 vs 0.2927",
    )

    # 9. DR3->DR4 frequency-shift symmetry (no one-sided merger bias)
    ds = summary["df_symmetry_and_ltte"]
    check(
        results, "09_dr3_dr4_df_symmetry_and_zero_neowise_dust",
        ds["all_1_1_z_gt_pos5"] == 40 and ds["all_1_1_z_lt_neg5"] == 47 and ds["all_1_1_binom_p"] > 0.50
        and ds["clean_1_1_z_gt_pos5"] == 16 and ds["clean_1_1_z_lt_neg5"] == 18
        and ds["neowise_10yr_confirmed_monotonic_dust_rise_in_16_fast_decay"] == 0,
        f"all +5/-5={ds['all_1_1_z_gt_pos5']}/{ds['all_1_1_z_lt_neg5']} (p={ds['all_1_1_binom_p']}), clean={ds['clean_1_1_z_gt_pos5']}/{ds['clean_1_1_z_lt_neg5']}, NEOWISE dust=0/16",
    )

    # 10. All 37 unique sub-0.22 d NSS hierarchical triples & direct LTTE confirmation (4/13, 4/6 in 1200-1750 d)
    t_11 = [r for r in triples if r["dr3_class"] == "MATCH_1_1"]
    t_z5 = [r for r in t_11 if abs(fval(r, "z_df")) > 5.0]
    t_res = [r for r in t_11 if 1200.0 <= fval(r, "p_nss") <= 1750.0]
    t_res_z5 = [r for r in t_res if abs(fval(r, "z_df")) > 5.0]
    t_sh = [r for r in t_11 if fval(r, "p_nss") < 1000.0]
    t_sh_z5 = [r for r in t_sh if abs(fval(r, "z_df")) > 5.0]
    check(
        results, "10_37_triples_and_direct_ltte_resonance",
        len(triples) == 37 and len(t_11) == 13 and len(t_z5) == 4
        and len(t_res) == 6 and len(t_res_z5) == 4 and len(t_sh) == 5 and len(t_sh_z5) == 0
        and ds["ltte_z5_fisher_p"] < 2e-4,
        f"N_triples={len(triples)}, 1:1={len(t_11)}, |z|>5={len(t_z5)}/13 (4/6 in 1200-1750d vs 0/5 <1000d, p={ds['ltte_z5_fisher_p']})",
    )

    # 11. V636 Ser (1208461655152994432) & LTTE velocity amplitude consistency (2-7 km/s)
    v636 = [r for r in triples if r["source_id"] == "1208461655152994432"]
    dvs = [fval(r, "dv_ltte_kms") for r in t_z5]
    check(
        results, "11_v636_ser_and_ltte_velocity_range",
        len(v636) == 1 and abs(fval(v636[0], "p_nss") - 1511.55) < 0.5 and fval(v636[0], "z_df") < -8.0
        and min(dvs) > 1.5 and max(dvs) < 8.0,
        f"V636 Ser P_out={fval(v636[0], 'p_nss'):.1f}d z={fval(v636[0], 'z_df'):+.2f}; 4-hit |dv_r|={min(dvs):.2f}-{max(dvs):.2f} km/s",
    )

    # 12. Wide resolved CPM tertiary census (d <= 500 pc: 38/127 vs 22/82)
    cpm_sub = [r for r in cpm if r["sample"] == "SUB_022D"]
    cpm_ctrl = [r for r in cpm if r["sample"] == "CTRL_035_045D"]
    check(
        results, "12_wide_cpm_tertiary_census_500pc",
        len(cpm_sub) == 38 and len(cpm_ctrl) == 22
        and abs(summary["kozai_lidov_and_inverted_hierarchy"]["wide_cpm_d_le_500pc_sub_pct"] - 29.92) < 0.05
        and abs(summary["kozai_lidov_and_inverted_hierarchy"]["wide_cpm_d_le_500pc_ctrl_pct"] - 26.83) < 0.05,
        f"sub-0.22d={len(cpm_sub)}/127 (29.92%) vs ctrl={len(cpm_ctrl)}/82 (26.83%)",
    )

    # 13. Inverted-hierarchy brighter-primary excess recomputed from wide CPM CSV
    s_dg = [fval(r, "dg_comp_minus_target") for r in cpm_sub]
    c_dg = [fval(r, "dg_comp_minus_target") for r in cpm_ctrl]
    s_br = sum(1 for x in s_dg if x < 0.0)
    c_br = sum(1 for x in c_dg if x < 0.0)
    s_2m = sum(1 for x in s_dg if x < -2.0)
    c_2m = sum(1 for x in c_dg if x < -2.0)
    check(
        results, "13_inverted_hierarchy_brighter_primary_excess",
        s_br == 22 and c_br == 5 and s_2m == 15 and c_2m == 3
        and abs(statistics.median(s_dg) - (-1.20)) < 0.05 and abs(statistics.median(c_dg) - 3.42) < 0.05
        and summary["kozai_lidov_and_inverted_hierarchy"]["dg_mw_p"] < 1e-3,
        f"brighter: {s_br}/38 ({100*s_br/38:.1f}%) vs {c_br}/22 ({100*c_br/22:.1f}%); med dG={statistics.median(s_dg):+.2f} vs {statistics.median(c_dg):+.2f} mag",
    )

    # 14. Direct ((2+1)+1) hierarchical quadruple DR4 1108016113998328960 + 5 wide >=4-star multiples
    quad = [r for r in triples if r["source_id"] == "1108016113998328960"]
    n_ge2 = sum(1 for r in cpm_sub if int(float(r["n_cpm"])) >= 2)
    check(
        results, "14_quadruple_1108016113998328960_and_wide_multiples",
        len(quad) == 1 and quad[0]["comp_id"] == "1108016217077543808"
        and fval(quad[0], "significance") > 75.0 and abs(fval(quad[0], "p_nss") - 1342.52) < 0.5
        and abs(fval(quad[0], "s_au") - 1945.1) < 2.0 and n_ge2 == 5,
        f"1108016113998328960: P_in={fval(quad[0],'period_d'):.6f}d, NSS={fval(quad[0],'p_nss'):.1f}d ({fval(quad[0],'significance'):.1f}s), wide G={fval(quad[0],'comp_g'):.2f} @ {fval(quad[0],'s_au'):.0f} AU; wide n_cpm>=2: {n_ge2}",
    )

    # 15. Compact blue 2P double-period aliasing proof (J184847+115720 = 4504497623459700992) + GSP-Phot impostor removal
    raw_blue = [r for r in clean if fval(r, "bp_rp") <= 0.55 and fval(r, "M_G_raw") >= 3.5]
    j1848 = [r for r in raw_blue if r["source_id"] == "4504497623459700992"]
    b_vet = [r for r in vet69 if r["vet_group"] == "BLUE_COMPACT_PCEB_SDB"]
    over_dered = [r for r in b_vet if fval(r, "bp_rp") > 1.0]
    ratio_2p = fval(j1848[0], "period_d") / 0.10683 if j1848 else 0.0
    check(
        results, "15_compact_blue_2p_alias_and_gsp_phot_impostors",
        len(raw_blue) == 5 and len(over_dered) == 3 and len(j1848) == 1
        and abs(ratio_2p - 2.0) < 0.001 and fval(j1848[0], "derived_primary_ecl_depth") > 2.0,
        f"raw-blue={len(raw_blue)}, GSP-Phot impostors={len(over_dered)}, J184847 P_DR4/P_true={ratio_2p:.5f}",
    )

    # 16. Two eRASS1 X-ray-detected ultra-short (P = 0.201 d) M+M contact binaries
    x_hits = [r for r in vet69 if r["heasarc"] != "NONE"]
    x_ids = {r["source_id"] for r in x_hits}
    check(
        results, "16_erass1_ultrashort_mm_coronal_binaries",
        len(vet69) == 69 and x_ids == {"5377606784711441792", "5859010010853105408"},
        f"vet69={len(vet69)}, eRASS1 hits={sorted(x_ids)}",
    )

    passed = sum(1 for _, ok, _ in results if ok)
    for name, ok, detail in results:
        print(f"[{'PASS' if ok else 'FAIL'}] {name}: {detail}")
    print(f"\nSUMMARY: {passed}/{len(results)} CHECKS PASSED")
    return 0 if passed == len(results) else 1


if __name__ == "__main__":
    sys.exit(main())
