#!/usr/bin/env python3
"""WP-V2-7: generate five figure pairs (SVG + 300-dpi PNG) for the hardened
Celluquence v2.3 identifiability, calibration, comparator and diagnostics
package.  v2.3 regenerates ONLY fig4_comparator_scorecard from the refreshed
literature comparator scorecard; fig1/fig2/fig3/fig5 are preserved
byte-identically.

Every figure is derived from files produced in WP-V2-1..WP-V2-6 under
results/celluquence_v2_model_hardening/. No external data are added.
"""
from __future__ import annotations

import hashlib
import json
import struct
import sys
from datetime import datetime, timezone
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import ListedColormap
import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(Path(__file__).resolve().parent))
import wp_state  # noqa: E402

OUT = ROOT / "results" / "reproduced" / "pipeline"
FIG = OUT / "figures"
SAVE_METADATA = {"Date": None}
DISCLAIMER = "Synthetic / exploratory diagnostics only — no biological or clinical validation claim."


def utc_now() -> str:
    return datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")


def sha256_file(p: Path) -> str:
    h = hashlib.sha256()
    with p.open("rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def png_dpi(path: Path) -> tuple[float, float] | None:
    data = path.read_bytes()
    if data[:8] != b"\x89PNG\r\n\x1a\n":
        return None
    pos = 8
    while pos + 8 <= len(data):
        length = struct.unpack(">I", data[pos:pos + 4])[0]
        ctype = data[pos + 4:pos + 8]
        chunk = data[pos + 8:pos + 8 + length]
        if ctype == b"pHYs" and len(chunk) >= 9:
            xppu, yppu, unit = struct.unpack(">IIB", chunk[:9])
            if unit == 1:
                return xppu * 0.0254, yppu * 0.0254
        pos += 12 + length
    return None


def save_pair(fig, base: str) -> list[Path]:
    png = FIG / f"{base}.png"
    svg = FIG / f"{base}.svg"
    fig.savefig(png, dpi=300, bbox_inches="tight", metadata={"Software": "Celluquence v2.3 WP-V2-7"})
    fig.savefig(svg, bbox_inches="tight", metadata=SAVE_METADATA)
    plt.close(fig)
    return [png, svg]


FIG1_SLICE = {
    "delta_bio": 0.05, "k": 4, "beta": 0.75, "P": 20,
    "N_single": 20, "gamma_1": 1.0,
}


def fig1_phase_diagram() -> list[Path]:
    grid = pd.read_csv(OUT / "phase_diagram_grid.csv")
    sl = grid[
        (grid["P"] == FIG1_SLICE["P"])
        & (grid["N_single"] == FIG1_SLICE["N_single"])
        & (grid["gamma_1"] == FIG1_SLICE["gamma_1"])
        & np.isclose(grid["delta_bio"].astype(float), FIG1_SLICE["delta_bio"])
        & (grid["k"].astype(int) == FIG1_SLICE["k"])
        & np.isclose(grid["beta"].astype(float), FIG1_SLICE["beta"])
    ].copy()
    phase_code = {"PHASE_I_BIAS_WALL": 0, "PHASE_II_STAT_OR_ATTRITION": 1, "PHASE_III_IDENTIFIABLE": 2}
    piv = sl.pivot(index="sigma_delta", columns="pi_delta", values="phase")
    xs = piv.columns.to_numpy(float); ys = piv.index.to_numpy(float)
    Z = np.vectorize(lambda s: phase_code[s])(piv.to_numpy())
    fig, axes = plt.subplots(1, 2, figsize=(11.5, 4.4), constrained_layout=True)
    cmap = ListedColormap(["#d73027", "#fee08b", "#1a9850"])
    ax = axes[0]
    im = ax.imshow(Z, origin="lower", aspect="auto", cmap=cmap, vmin=-0.5, vmax=2.5,
                   extent=[xs[0], xs[-1], ys[0], ys[-1]])
    ax.set_xticks(xs); ax.set_yticks(ys)
    ax.set_xlabel("pi_delta (dissociation-affected fraction)")
    ax.set_ylabel("sigma_delta")
    ax.set_title(
        "Phase diagram slice\n(delta_bio=0.05, k=4, beta=0.75, P=20, N_single=20, gamma_1=1)",
        fontsize=10,
    )
    cbar = fig.colorbar(im, ax=ax, ticks=[0, 1, 2])
    cbar.ax.set_yticklabels(["I bias wall", "II stat/attrition", "III identifiable"], fontsize=8)
    ax2 = axes[1]
    pmin = sl.pivot(index="sigma_delta", columns="pi_delta", values="p_min").to_numpy(float)
    deff = sl.pivot(index="sigma_delta", columns="pi_delta", values="d_eff").to_numpy(float)
    masked = np.ma.masked_where(deff <= 0.0, np.log10(np.maximum(pmin, 1.0)))
    cmap2 = plt.get_cmap("viridis").copy(); cmap2.set_bad("#d9d9d9")
    im2 = ax2.imshow(masked, origin="lower", aspect="auto", cmap=cmap2,
                     extent=[xs[0], xs[-1], ys[0], ys[-1]])
    cmap2.set_bad("#d9d9d9")
    ax2.set_xticks(xs); ax2.set_yticks(ys)
    ax2.set_xlabel("pi_delta (dissociation-affected fraction)")
    ax2.set_ylabel("sigma_delta")
    ax2.set_title("Minimum feasible patient count p_min (log10)\ngray = infeasible bias wall", fontsize=10)
    fig.colorbar(im2, ax=ax2, label="log10(p_min)")
    fig.suptitle(
        "Figure 1. Hardened tripartite identifiability phase diagram (full-factorial analytic grid; empirical Type I integrated)",
        fontsize=12,
    )
    fig.text(0.5, -0.02, DISCLAIMER, ha="center", fontsize=8, style="italic")
    return save_pair(fig, "fig1_identifiability_phase_diagram")


def fig2_design_frontier() -> list[Path]:
    fr = pd.read_csv(OUT / "design_frontier_pmin.csv")
    sl = fr[
        (fr["N_single"] == FIG1_SLICE["N_single"])
        & (fr["gamma_1"] == FIG1_SLICE["gamma_1"])
        & np.isclose(fr["delta_bio"].astype(float), FIG1_SLICE["delta_bio"])
        & (fr["k"].astype(int) == FIG1_SLICE["k"])
        & np.isclose(fr["beta"].astype(float), FIG1_SLICE["beta"])
    ].copy()
    status_order = [
        "INFEASIBLE_BIAS_WALL",
        "ATTRITION_WALL_RETENTION_LT_0.50",
        "STAT_WALL_EMPIRICAL_TYPE1_GT_0.075",
        "STAT_WALL_POWER_LT_0.80_AT_P60",
        "FRONTIER_PMIN",
    ]
    status_code = {s: i for i, s in enumerate(status_order)}
    piv = sl.pivot(index="sigma_delta", columns="pi_delta", values="design_status")
    xs = piv.columns.to_numpy(float); ys = piv.index.to_numpy(float)
    Z = np.vectorize(status_code.get)(piv.to_numpy())
    fig, axes = plt.subplots(1, 2, figsize=(11.5, 4.4), constrained_layout=True)
    ax = axes[0]
    cmap = ListedColormap(["#d73027", "#fdae61", "#984ea3", "#4d4d4d", "#2b83ba"])
    im = ax.imshow(Z, origin="lower", aspect="auto", cmap=cmap, vmin=-0.5, vmax=4.5,
                   extent=[xs[0], xs[-1], ys[0], ys[-1]])
    ax.set_xticks(xs); ax.set_yticks(ys)
    ax.set_xlabel("pi_delta (dissociation-affected fraction)")
    ax.set_ylabel("sigma_delta")
    ax.set_title(
        "Design frontier status (P collapsed out)\n(delta_bio=0.05, k=4, beta=0.75, N_single=20, gamma_1=1)",
        fontsize=9.5,
    )
    cb = fig.colorbar(im, ax=ax, ticks=[0, 1, 2, 3, 4])
    cb.ax.set_yticklabels(
        ["bias wall", "attrition wall", "stat wall >0.075", "power wall at P60", "frontier p_min"],
        fontsize=7,
    )
    ax2 = axes[1]
    feas = fr[fr["design_status"] == "FRONTIER_PMIN"].copy()
    sc = ax2.scatter(feas["d_eff"], feas["p_min"], c=feas["retention"],
                     s=6, alpha=0.35, cmap="plasma", rasterized=True)
    ax2.axhline(1, color="gray", lw=0.8, ls="--")
    ax2.set_xlabel("d_eff = delta_bio - bias_cgf")
    ax2.set_ylabel("p_min (patients)")
    ax2.set_title(
        "Feasible frontier points across 6,075 unique non-P configs\n(colored by retention = min(k**(beta-1), 1))",
        fontsize=10,
    )
    fig.colorbar(sc, ax=ax2, label="retention")
    fig.suptitle(
        "Figure 2. Hardened design frontier: bias/attrition/stat walls and minimum feasible patient count (power >= 0.80, empirical Type I <= 0.075)",
        fontsize=11,
    )
    fig.text(0.5, -0.02, DISCLAIMER, ha="center", fontsize=8, style="italic")
    return save_pair(fig, "fig2_design_frontier")


def fig3_small_p_inference() -> list[Path]:
    bench = pd.read_csv(OUT / "sim_inference_methods_benchmark.csv")
    methods = sorted(bench["method"].unique())
    scenarios = sorted(bench["scenario"].unique())
    fig, axes = plt.subplots(1, 3, figsize=(14.5, 4.4), constrained_layout=True)

    ax = axes[0]
    g = bench[(bench["scenario"] == "gaussian") & (bench["shift"] == 0.0)].copy()
    for m in methods:
        sub = g[g["method"] == m].sort_values("P")
        ax.plot(sub["P"], sub["reject_rate"], marker="o", ms=3, label=m)
    ax.axhline(0.05, color="gray", ls="--", lw=0.8, label="nominal 0.05")
    ax.set_xscale("log")
    ax.set_xticks(sorted(bench["P"].unique()))
    ax.set_xticklabels([str(int(p)) for p in sorted(bench["P"].unique())])
    ax.set_xlabel("patient count P"); ax.set_ylabel("null reject rate")
    ax.set_title("Gaussian null calibration by method (shift=0)", fontsize=10)
    ax.legend(fontsize=6.5, frameon=False)

    ax = axes[1]
    matrix = bench[bench["shift"] == 0.0].groupby(["method", "scenario"])["reject_rate"].mean().unstack()
    matrix = matrix.reindex(index=methods, columns=scenarios)
    im = ax.imshow(matrix.to_numpy(float), aspect="auto", cmap="magma", vmin=0, vmax=0.25)
    ax.set_xticks(range(len(scenarios)))
    ax.set_xticklabels(scenarios, rotation=35, ha="right", fontsize=7)
    ax.set_yticks(range(len(methods)))
    ax.set_yticklabels(methods, fontsize=7)
    ax.set_title("Mean null reject rate across P=6..30\n(7 methods x 7 scenarios, shift=0)", fontsize=10)
    for i in range(matrix.shape[0]):
        for j in range(matrix.shape[1]):
            ax.text(j, i, f"{matrix.iloc[i, j]:.3f}", ha="center", va="center",
                    fontsize=6, color="white" if matrix.iloc[i, j] > 0.12 else "black")
    fig.colorbar(im, ax=ax, label="mean null reject rate")

    ax = axes[2]
    sub = bench[(bench["scenario"] == "shifted_exp_pos") & (bench["shift"] == 0.0)
                & (bench["method"] == "student_t")].sort_values("P")
    ax.errorbar(sub["P"] - 0.4, sub["reject_left"], yerr=2 * sub["mc_se"],
                fmt="o-", label="left-tail reject - 2 MC SE", color="#1f78b4")
    ax.errorbar(sub["P"] + 0.4, sub["reject_right"], yerr=2 * sub["mc_se"],
                fmt="s-", label="right-tail reject + 2 MC SE", color="#e31a1c")
    ax.set_xscale("log")
    ax.set_xticks(sorted(bench["P"].unique()))
    ax.set_xticklabels([str(int(p)) for p in sorted(bench["P"].unique())])
    ax.set_xlabel("patient count P"); ax.set_ylabel("tail reject rate")
    ax.set_title("Shifted-exp small-P asymmetry (Student-t, shift=0)", fontsize=10)
    ax.legend(fontsize=7, frameon=False)
    fig.suptitle("Figure 3. Small-P inference method benchmark (7 methods x 7 scenarios x P=6..30; 2,000 replicates/condition)",
                 fontsize=12)
    fig.text(0.5, -0.02,
             "exact_sign_flip: calibrated permutation p-values; no sign-flip CI is derived (CI coverage/width NaN, never copied from Student-t). "
             + DISCLAIMER, ha="center", fontsize=7.5, style="italic")
    return save_pair(fig, "fig3_small_p_inference")


def fig4_comparator_scorecard() -> list[Path]:
    lit = pd.read_csv(OUT / "literature_comparator_scorecard.csv",
                      keep_default_na=False, na_values=[""])
    kstar = pd.read_csv(OUT / "kstar_recovery_benchmark.csv")
    C6 = "C6_celluquence_v2_tripartite_simplex"
    c6 = lit[lit["method"] == C6].copy()
    fig, axes = plt.subplots(2, 2, figsize=(12.2, 8.4), constrained_layout=True)

    ax = axes[0, 0]
    s5 = c6[c6["suite"] == "S5_gene_specific_dissociation_sigma"].sort_values("sigma_delta")
    ax.plot(s5["sigma_delta"], s5["raw_Delta_E_cal_mean"], "o-", label="raw Delta_E_cal (bulk)")
    ax.plot(s5["sigma_delta"], s5["Delta_E_cal_cell_matched_mean"], "s-", label="cell-matched Delta_E_cal")
    ax.plot(s5["sigma_delta"], s5["rho_perp_mean"], "^-",
            label="rho_perp (synthetic legacy rho_basis='modules')")
    ax.set_xlabel("sigma_delta (curated dissociation stress)")
    ax.set_ylabel("mean metric value")
    ax.set_title("C6 S5: raw Delta_E rises while synthetic rho_perp falls\n(legacy modules basis; separate residual metric, not a contrast)", fontsize=9.5)
    ax.legend(fontsize=6.5, frameon=False)
    ax.grid(alpha=0.25)

    ax = axes[0, 1]
    null = c6[c6["effect_level"] == "NULL_EFFECT"].copy()
    by_suite = null.groupby("suite")["reject_rate"].mean().sort_values(ascending=False)
    ax.bar(range(len(by_suite)), by_suite.to_numpy(), color="#6a3d9a", alpha=0.85)
    ax.axhline(0.05, color="gray", ls="--", lw=1, label="nominal 0.05")
    ax.set_xticks(range(len(by_suite)))
    ax.set_xticklabels(by_suite.index, rotation=25, ha="right", fontsize=7.5)
    ax.set_ylabel("mean null reject rate"); ax.set_ylim(0, max(0.25, float(by_suite.max()) * 1.25 + 0.02))
    ax.set_title("C6 null calibration across stress suites\n(per-suite NULL_EFFECT; S3 PCR is non-UMI stress)", fontsize=10)
    ax.legend(fontsize=7, frameon=False)

    ax = axes[1, 0]
    s4 = null[null["suite"] == "S4_cryptic_escort_injection"].copy()
    for et, col, marker in [
        ("CD45neg_platelet_CAF_endothelial", "#e31a1c", "o"),
        ("CD45pos_WBC", "#1f78b4", "s"),
    ]:
        sub = s4[s4["escort_type"] == et].sort_values("escort_fraction")
        ax.plot(sub["escort_fraction"], sub["reject_rate"], marker=marker, color=col, label=et)
        if "escort_fraction_estimate_mean" in sub:
            ax.plot(sub["escort_fraction"], sub["escort_fraction_estimate_mean"],
                    marker=marker, ls=":", color=col, alpha=0.7, label=f"est {et}")
    ax.axhline(0.05, color="gray", ls="--", lw=0.8)
    ax.set_xlabel("true synthetic escort fraction")
    ax.set_ylabel("reject rate / estimated fraction")
    ax.set_title("C6 cryptic escort injection: null rejection and estimator recovery", fontsize=10)
    ax.legend(fontsize=6.5, frameon=False)

    ax = axes[1, 1]
    step = kstar[kstar["scenario"] == "STEP_KSTAR_4"].sort_values("P")
    nullk = kstar[kstar["scenario"] == "PURE_NULL_KSTAR_NONE"].sort_values("P")
    ax.plot(step["P"], step["exact_recovery_rate"], "o-", label="k*=4 exact recovery")
    ax.plot(nullk["P"], nullk["false_kstar_alarm_rate"], "s-", label="pure-null false alarm")
    ax.set_xticks(sorted(kstar["P"].unique()))
    ax.set_ylim(0, 1.05)
    ax.set_xlabel("patient count P"); ax.set_ylabel("rate")
    ax.set_title("k* cooperative step-recovery simulation (500 replicates/P)", fontsize=10)
    ax.legend(fontsize=7, frameon=False)
    ax.grid(alpha=0.25)

    fig.suptitle("Figure 4. Synthetic literature comparator scorecard (v2.3 NULL_EFFECT/ALT_EFFECT), C6 calibration and k* recovery", fontsize=12)
    fig.text(0.5, -0.035,
             "Synthetic comparator rho_perp uses legacy rho_basis='modules'; GSE111065 fig5 uses the curated 20-gene U_dissoc basis. "
             "All six literature comparators are synthetic simulation-only illustrations; no biological/clinical validation claim. "
             + DISCLAIMER, ha="center", fontsize=7.0, style="italic")
    return save_pair(fig, "fig4_comparator_scorecard")


def fig5_exploratory_diagnostics() -> list[Path]:
    demo = pd.read_csv(OUT / "diagnostics/exploratory_tripartite_demo.csv")
    logo = pd.read_csv(OUT / "diagnostics/module_decomposition_and_logo.csv")
    mp = pd.read_csv(OUT / "diagnostics/mp_and_kish_peff.csv")
    ret = pd.read_csv(OUT / "diagnostics/retention_curve_by_k.csv")
    fig, axes = plt.subplots(2, 2, figsize=(12.0, 8.2), constrained_layout=True)

    ax = axes[0, 0]
    valid = demo[demo["cal_status"] == "OK"]
    ax.hist(valid["Delta_E_cal"].dropna(), bins=16, color="#7570b3", alpha=0.85)
    if len(valid):
        ax.axvline(valid["Delta_E_cal"].median(), color="black", ls="--", lw=1,
                   label=f"median={valid['Delta_E_cal'].median():.3f}")
    ax.set_xlabel("Delta_E_cal (leave-k-out calibrated)")
    ax.set_ylabel("pairs")
    ax.set_title(f"GSE111065 Tumor-Only Simplex: Delta_E_cal (valid n={len(valid)}/45)", fontsize=10)
    ax.legend(fontsize=8, frameon=False)

    ax = axes[0, 1]
    mp_sorted = mp.sort_values("m_p", ascending=False)
    ax.bar(mp_sorted["donor_or_lineage"], mp_sorted["m_p"], color="#66a61e", alpha=0.85)
    peff = float(mp["P_eff_kish"].iloc[0])
    ax.set_ylabel("matched pairs per lineage m_p")
    ax.set_xlabel("donor_or_lineage (exploratory grouping proxy)")
    ax.set_title(f"Kish P_eff = {peff:.4f} (P_total={int(mp['P_total_pairs'].iloc[0])}, sum m_p^2={int(mp['sum_m_p_sq'].iloc[0])})",
                 fontsize=10)
    ax.tick_params(axis="x", labelrotation=35, labelsize=8)

    ax = axes[1, 0]
    mod_means = logo.groupby("module")["module_projection_frac"].mean().sort_values(ascending=False)
    ax.bar(mod_means.index, mod_means.to_numpy(), color="#e7298a", alpha=0.85)
    ax.set_ylabel("mean module projection fraction")
    ax.set_xlabel("curated 4-module subspace (separate projections)")
    rho_med = float(demo["rho_perp"].median())
    ax.set_title(
        f"Separate biological-module projections (not projected out)\nrho_perp median={rho_med:.4f} orthogonal to 20-gene U_dissoc",
        fontsize=9.5,
    )

    ax = axes[1, 1]
    for donor, sub in ret.groupby("donor_or_lineage"):
        sub = sub.sort_values("k")
        ax.plot(sub["k"], sub["pool_retention_frac_N_minus_k_over_N"], marker="o", ms=3,
                label=f"{donor} (N={int(sub['single_pool_N'].iloc[0])})")
    ax.axhline(0.50, color="gray", ls="--", lw=0.8, label="retention 0.50")
    ax.set_xlabel("cluster size k")
    ax.set_ylabel("(N-k)/N retention proxy")
    ax.set_title("Single-CTC same-lineage pool retention by k (all 7 lineages)", fontsize=10)
    ax.legend(fontsize=6, frameon=False, ncol=2)

    fig.suptitle("Figure 5. GSE111065 exploratory Tumor-Only Simplex Mode diagnostics (v2.2; not confirmatory; no clinical claim)",
                 fontsize=12)
    fig.text(0.5, -0.02,
             "EXPLORATORY ONLY — A_0=Ptilde from all eligible same-lineage single CTCs; no single CTC is used as an escort reference; "
             "escort mode BLOCKED_NO_PURIFIED_EXTERNAL_ESCORT_REF_ON_DISK; rho_perp is orthogonal to the 20-gene U_dissoc subspace "
             "and module projections are separate. " + DISCLAIMER,
             ha="center", fontsize=7.5, style="italic")
    return save_pair(fig, "fig5_exploratory_diagnostics")


PRESERVED_FIGURE_SHA256 = {
    "fig1_identifiability_phase_diagram.png": "f231f3d1fc23db627956a92880ebf929cf435be659da3f786dc82f5d6eece5a3",
    "fig1_identifiability_phase_diagram.svg": "382a43c2babbd02a199b8bd011d110a3bd14e1e32487defe72a0c8ff08cc2363",
    "fig2_design_frontier.png": "964329565e45bae7f80f524a9f6e9a668c4d85d3cc151bc7bcef613e5f07d912",
    "fig2_design_frontier.svg": "9754253f2fb3e8b1e1abb9450bc9745da31a500e3fc7922d6715056ea13c262b",
    "fig3_small_p_inference.png": "50e4aa3aa443b5bc927cc1866f53df7a5ba90dccc36de27d134c08c4a7f9e8f2",
    "fig3_small_p_inference.svg": "5bb47c7e449919132c652e160451c5164f1c313745681639ec84abfd3acbc873",
    "fig5_exploratory_diagnostics.png": "3c518906182939aa013e7c4278bde4c7adb5be003f49ff1d14d5188873c2ef30",
    "fig5_exploratory_diagnostics.svg": "0a8d0d846f70786ba25ec3aeac943511f402fda442cea19778d80a955d69eb96",
}


def main() -> int:
    FIG.mkdir(parents=True, exist_ok=True)
    # v2.3: regenerate ONLY fig4; never unlink or rewrite fig1/2/3/5.
    fig4_comparator_scorecard()
    files = sorted(p for p in FIG.iterdir() if p.is_file())
    checks = []
    checks.append(len(files) == 10 and all(p.suffix in {".png", ".svg"} for p in files))
    pngs = [p for p in files if p.suffix == ".png"]
    svgs = [p for p in files if p.suffix == ".svg"]
    checks.append(len(pngs) == 5 and len(svgs) == 5)
    dpi_ok = True
    dpi_values = {}
    for p in pngs:
        d = png_dpi(p)
        dpi_values[p.name] = d
        if d is None or abs(d[0] - 300) > 0.5 or abs(d[1] - 300) > 0.5:
            dpi_ok = False
    checks.append(dpi_ok)
    checks.append(all(p.stat().st_size > 10_000 for p in files))
    checks.append(all("<svg" in p.read_text(encoding="utf-8", errors="replace")[:500] for p in svgs))
    preserved_ok = all(
        (FIG / name).is_file() and sha256_file(FIG / name) == digest
        for name, digest in PRESERVED_FIGURE_SHA256.items()
    )
    checks.append(preserved_ok)
    manifest = {
        "utc": utc_now(),
        "wp": "WP-V2-7",
        "contract_version": "WP-V2-7-FIGURES-v2.3",
        "engine": "python_fallback",
        "status": "FIGURES_GENERATED" if all(checks) else "FAILED",
        "disclaimer": DISCLAIMER,
        "figures_dir": "figures",
        "pairs": 5,
        "regenerated_only": ["figures/fig4_comparator_scorecard.png", "figures/fig4_comparator_scorecard.svg"],
        "preserved_unchanged": [
            f"figures/{name}" for name in sorted(PRESERVED_FIGURE_SHA256)
        ],
        "fig4_rho_basis_note": (
            "fig4 synthetic literature comparator rho_perp uses legacy rho_basis='modules'; "
            "GSE111065 fig5 diagnostics use the curated 20-gene U_dissoc basis."
        ),
        "files": [{"path": f"figures/{p.name}", "bytes": p.stat().st_size,
                   "sha256": sha256_file(p)} for p in files],
        "png_dpi_parsed": {k: (list(v) if v else None) for k, v in dpi_values.items()},
        "checks": f"{sum(checks)}/{len(checks)}",
    }
    (OUT / "wp_v2_7_figures.json").write_text(json.dumps(manifest, indent=2), encoding="utf-8")
    print(json.dumps({
        "wp": "WP-V2-7", "status": manifest["status"], "pairs": 5,
        "files": len(files), "checks": manifest["checks"],
        "regenerated_only": manifest["regenerated_only"],
        "preserved_unchanged_count": len(PRESERVED_FIGURE_SHA256),
        "png_dpi_parsed": manifest["png_dpi_parsed"],
    }, indent=2))
    if all(checks):
        wp_state.append_log(
            "WP-V2-7 | python3 scripts/celluquence_v2/py_bridge/run_wp_v2_7.py | exit=0 | "
            "figure_pairs=5 (only fig4 regenerated; fig1/2/3/5 preserved) | engine=python_fallback"
        )
        return 0
    return 1


if __name__ == "__main__":
    raise SystemExit(main())
