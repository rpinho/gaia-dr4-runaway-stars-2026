"""
Generate publication-grade diagnostic plots in plots/:
  1. fig1_velocity_vs_radius.png: v_gc vs r_gc with MW escape velocity curves,
     positive controls, ZP-corrected Gaia DR4 background, and Tier-1/2 unreported candidates.
  2. fig2_3d_backward_orbits.png: Face-on (X, Y) and edge-on (X, Z) 3D backward orbits
     comparing S5-HVS1 (Sgr A*), HVS3 (LMC), and our top unreported Gaia DR4 candidates.
"""

from __future__ import annotations

from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

from coords import (
    DEFAULT_MW_POTENTIAL,
    HEAVY_MW_POTENTIAL,
    LMC_POS_GC,
    R_SUN_KPC,
    icrs_to_galactocentric,
    integrate_backward_orbit,
)

BASE = Path(__file__).resolve().parents[1]
DATA_DIR = BASE / "data"
PLOTS_DIR = BASE / "plots"
PLOTS_DIR.mkdir(parents=True, exist_ok=True)

TIER1_SIDS = [5702846138134737152, 6319177312362752384]
TIER2_SIDS = [6036514244636913408]

SHORT_LABELS = {
    5702846138134737152: "DR4 5702...7152\n(Halo giant, P=0.81)",
    6319177312362752384: "DR4 6319...2384\n(Halo giant*, P=0.92)",
    6036514244636913408: "DR4 6036...3408\n(GC d=1.33 kpc, P=0.55)",
}


def make_fig1():
    pc = pd.read_csv(DATA_DIR / "positive_controls.csv")
    mc = pd.read_csv(DATA_DIR / "sweep_a_mc.csv")
    vet = pd.read_csv(DATA_DIR / "zp_survivors_vetted.csv")

    fig, ax = plt.subplots(figsize=(10.5, 6.6), dpi=180)

    # Escape velocity curves
    r_grid = np.linspace(1.0, 110.0, 400)
    vesc_def = DEFAULT_MW_POTENTIAL.v_esc(r_grid, np.zeros_like(r_grid), np.zeros_like(r_grid))
    vesc_200 = DEFAULT_MW_POTENTIAL.v_esc(r_grid, np.zeros_like(r_grid), np.zeros_like(r_grid), r_trunc=200.0)
    vesc_hvy = HEAVY_MW_POTENTIAL.v_esc(r_grid, np.zeros_like(r_grid), np.zeros_like(r_grid))

    ax.fill_between(r_grid, vesc_200, vesc_hvy, color="#3b82f6", alpha=0.10, label=r"$v_{\rm esc}$ range (200 kpc to Heavy Halo)")
    ax.plot(r_grid, vesc_def, color="#1d4ed8", lw=2.2, label=r"Default MW $v_{\rm esc}(r,\infty)$ ($v_{\rm esc}(R_\odot)=559$ km/s)")
    ax.plot(r_grid, vesc_200, color="#60a5fa", lw=1.3, ls="--", label=r"Truncated $v_{\rm esc}(r, 200\ {\rm kpc})$")
    ax.plot(r_grid, vesc_hvy, color="#1e3a8a", lw=1.3, ls=":", label=r"Heavy Halo $v_{\rm esc}(r,\infty)$")

    # Background ZP-corrected Gaia DR4 clean sample (subsample for crisp plotting)
    bg = mc[np.isfinite(mc["v_gc_zpcorr"]) & (mc["v_gc_zpcorr"] < 900)].copy()
    if len(bg) > 4000:
        bg = bg.sample(4000, random_state=42)
    ax.scatter(
        bg["r_gc_med"], bg["v_gc_zpcorr"],
        s=6, c="#94a3b8", alpha=0.25, edgecolors="none", rasterized=True,
        label="Clean Gaia DR4 6D sample (ZP-corrected, N=25,471)"
    )

    # Positive controls
    pc_ok = pc[pc["found_dr4"] == True].copy()
    ax.scatter(
        pc_ok["r_gc_kpc"], pc_ok["v_gc_kms"],
        s=55, marker="D", facecolors="none", edgecolors="#0f766e", lw=1.5, zorder=5,
        label="Positive Controls (13 known HVS / runaways)"
    )
    for _, r in pc_ok.iterrows():
        if r["name"] in ("S5-HVS1", "HVS1", "HE 0437-5439 (HVS3)", "LP 40-365", "PG 1610+062"):
            if r["name"] == "S5-HVS1":
                dx, dy = 10, -4
            elif r["name"] == "PG 1610+062":
                dx, dy = 10, -4
            elif r["name"] == "LP 40-365":
                dx, dy = -56, 12
            elif r["name"] == "HVS1":
                dx, dy = -34, 16
            else:
                dx, dy = 4, 18
            lbl = "HVS3 (LMC)" if "HE 0437" in r["name"] else r["name"]
            ax.annotate(lbl, (r["r_gc_kpc"], r["v_gc_kms"]), xytext=(dx, dy),
                        textcoords="offset points", fontsize=8, color="#0f766e", fontweight="bold")

    # Tier 1 Gold Unreported Survivors
    colors_t1 = ["#ea580c", "#dc2626"]
    offsets = {
        6319177312362752384: (-10, 88),
        5702846138134737152: (16, -42),
    }
    for sid, col in zip(TIER1_SIDS, colors_t1):
        r = vet[vet["source_id"] == sid].iloc[0]
        err_lo = max(r["v_gc_zp_med"] - r["v_gc_zp_p16"], 1.0)
        err_hi = max(r["v_gc_zp_p84"] - r["v_gc_zp_med"], 1.0)
        ax.errorbar(
            r["r_gc_zp_med"], r["v_gc_zp_med"], yerr=[[err_lo], [err_hi]],
            fmt="*", ms=14, color=col, mec="black", mew=0.8, elinewidth=1.5, capsize=3, zorder=8
        )
        dx, dy = offsets[sid]
        ax.annotate(
            SHORT_LABELS[sid],
            (r["r_gc_zp_med"], r["v_gc_zp_med"]),
            xytext=(dx, dy), textcoords="offset points",
            fontsize=8.2, fontweight="bold", color=col,
            arrowprops=dict(arrowstyle="->", color=col, lw=0.9),
            bbox=dict(boxstyle="round,pad=0.22", fc="white", ec=col, alpha=0.90, lw=0.8),
            zorder=9,
        )

    # Tier 2 Sgr A* candidate
    r2 = vet[vet["source_id"] == TIER2_SIDS[0]].iloc[0]
    err_lo = max(r2["v_gc_zp_med"] - r2["v_gc_zp_p16"], 1.0)
    err_hi = max(r2["v_gc_zp_p84"] - r2["v_gc_zp_med"], 1.0)
    ax.errorbar(
        r2["r_gc_zp_med"], r2["v_gc_zp_med"], yerr=[[err_lo], [err_hi]],
        fmt="s", ms=8, color="#d97706", mec="black", mew=0.8, elinewidth=1.4, capsize=3, zorder=7,
        label="Tier-2 Borderline GC Candidate (DR4 6036...3408)"
    )
    ax.annotate(
        SHORT_LABELS[TIER2_SIDS[0]],
        (r2["r_gc_zp_med"], r2["v_gc_zp_med"]),
        xytext=(-48, 48), textcoords="offset points",
        fontsize=8.0, fontweight="semibold", color="#b45309",
        arrowprops=dict(arrowstyle="->", color="#b45309", lw=0.9),
        bbox=dict(boxstyle="round,pad=0.2", fc="white", ec="#d97706", alpha=0.90, lw=0.8),
        zorder=9,
    )

    # Dummy handle for Tier-1 stars
    ax.scatter([], [], marker="*", s=140, color="#dc2626", edgecolors="black", linewidths=0.8,
               label="Tier-1 Unreported Unbound Survivors (ZP-corrected, P ≥ 0.81)")

    ax.axvline(R_SUN_KPC, color="#64748b", ls=":", lw=1.0, alpha=0.6)
    ax.text(R_SUN_KPC + 0.5, 220, r"$R_\odot$", fontsize=9, color="#475569")

    ax.set_xscale("log")
    ax.set_xlim(1.5, 115)
    ax.set_ylim(180, 1850)
    ax.set_xlabel("Galactocentric Radius $r_{\\rm GC}$ (kpc)", fontsize=11)
    ax.set_ylabel("Galactocentric Speed $v_{\\rm GC}$ (km s$^{-1}$)", fontsize=11)
    ax.set_title("Gaia DR4 Unbound Runaway Star Sweep: Galactocentric Speed vs. Escape Velocity", fontsize=12.5, fontweight="bold")
    ax.grid(True, which="both", alpha=0.22)
    ax.legend(loc="upper right", fontsize=8.3, framealpha=0.94)
    fig.tight_layout()
    out_path = PLOTS_DIR / "fig1_velocity_vs_radius.png"
    fig.savefig(out_path)
    plt.close(fig)
    print(f"Saved {out_path}")


def make_fig2():
    vet = pd.read_csv(DATA_DIR / "zp_survivors_vetted.csv")
    pc = pd.read_csv(DATA_DIR / "positive_controls.csv")

    fig, (ax_xy, ax_xz) = plt.subplots(1, 2, figsize=(12.2, 5.8), dpi=180)

    # Galactic disk circle in XY (R = 15 kpc) and slab in XZ
    theta = np.linspace(0, 2 * np.pi, 200)
    ax_xy.plot(15.0 * np.cos(theta), 15.0 * np.sin(theta), color="#94a3b8", ls="--", lw=1.0, alpha=0.7, label="Galactic Disk ($R=15$ kpc)")
    ax_xy.plot(R_SUN_KPC * np.cos(theta), R_SUN_KPC * np.sin(theta), color="#cbd5e1", ls=":", lw=0.9, alpha=0.7)
    ax_xz.plot([-15.0, 15.0], [0.0, 0.0], color="#94a3b8", ls="--", lw=1.5, alpha=0.8, label="Galactic Midplane ($z=0$)")

    # Sgr A* and Sun
    for ax in (ax_xy, ax_xz):
        ax.scatter([0], [0], marker="+", s=110, c="black", lw=2.0, zorder=10, label="Sgr A* (Galactic Center)")
        ax.scatter([-R_SUN_KPC], [0], marker="o", s=55, c="#eab308", ec="black", lw=0.8, zorder=10, label="Sun")

    # Positive control: S5-HVS1 (traced back 10 Myr to Sgr A*)
    s5 = pc[pc["name"] == "S5-HVS1"].iloc[0]
    pos_s5, vel_s5 = icrs_to_galactocentric(343.71535, -51.19474, 8.88, float(s5["pmra"]), float(s5["pmdec"]), 1017.0)
    orb_s5 = integrate_backward_orbit(pos_s5, vel_s5, t_back_myr=12.0, n_steps=200)
    p_s5 = orb_s5["pos_kpc"]
    ax_xy.plot(p_s5[:, 0], p_s5[:, 1], color="#0f766e", ls=":", lw=1.6, label="S5-HVS1 (Control -> Sgr A*)")
    ax_xy.scatter([p_s5[0, 0]], [p_s5[0, 1]], marker="D", s=45, c="#0f766e", zorder=8)
    ax_xz.plot(p_s5[:, 0], p_s5[:, 2], color="#0f766e", ls=":", lw=1.6)
    ax_xz.scatter([p_s5[0, 0]], [p_s5[0, 2]], marker="D", s=45, c="#0f766e", zorder=8)

    # Top unreported candidates (Tier 1 + Tier 2)
    plot_specs = [
        (5702846138134737152, "#ea580c", "DR4 5702...7152 (Halo giant, [M/H]=-1.68)", 35.0),
        (6319177312362752384, "#dc2626", "DR4 6319...2384 (Halo giant*, [M/H]=-1.84)", 35.0),
        (6036514244636913408, "#d97706", "DR4 6036...3408 (GC d_min=1.33 kpc, [M/H]=-1.41)", 25.0),
    ]
    for sid, col, lbl, t_myr in plot_specs:
        r = vet[vet["source_id"] == sid].iloc[0]
        pos = np.array([r["x_gc_zp"], r["y_gc_zp"], r["z_gc_zp"]], dtype=float)
        vel = np.array([r["vx_gc_zp"], r["vy_gc_zp"], r["vz_gc_zp"]], dtype=float)
        orb = integrate_backward_orbit(pos, vel, t_back_myr=t_myr, n_steps=300)
        p = orb["pos_kpc"]

        ax_xy.plot(p[:, 0], p[:, 1], color=col, lw=2.1, label=lbl, zorder=6)
        ax_xy.scatter([p[0, 0]], [p[0, 1]], marker="*", s=130, c=col, ec="black", lw=0.7, zorder=9)
        ax_xy.scatter([p[-1, 0]], [p[-1, 1]], marker="o", s=22, c=col, alpha=0.6, zorder=6)

        ax_xz.plot(p[:, 0], p[:, 2], color=col, lw=2.1, zorder=6)
        ax_xz.scatter([p[0, 0]], [p[0, 2]], marker="*", s=130, c=col, ec="black", lw=0.7, zorder=9)
        ax_xz.scatter([p[-1, 0]], [p[-1, 2]], marker="o", s=22, c=col, alpha=0.6, zorder=6)

    ax_xy.set_xlim(-22, 22)
    ax_xy.set_ylim(-22, 22)
    ax_xy.set_aspect("equal")
    ax_xy.set_xlabel("$X_{\\rm GC}$ (kpc)  [+X toward Galactic Center]", fontsize=10.5)
    ax_xy.set_ylabel("$Y_{\\rm GC}$ (kpc)  [+Y along Galactic rotation]", fontsize=10.5)
    ax_xy.set_title("Face-On Galactocentric Backward Orbits (0 to $-35$ Myr)", fontsize=11.5, fontweight="bold")
    ax_xy.grid(True, alpha=0.25)
    ax_xy.legend(loc="lower left", fontsize=7.6, framealpha=0.93)

    ax_xz.set_xlim(-22, 22)
    ax_xz.set_ylim(-18, 18)
    ax_xz.set_aspect("equal")
    ax_xz.set_xlabel("$X_{\\rm GC}$ (kpc)", fontsize=10.5)
    ax_xz.set_ylabel("$Z_{\\rm GC}$ (kpc)  [+Z toward NGP]", fontsize=10.5)
    ax_xz.set_title("Edge-On Galactocentric Backward Orbits (Stars = Today)", fontsize=11.5, fontweight="bold")
    ax_xz.grid(True, alpha=0.25)

    fig.tight_layout()
    out_path = PLOTS_DIR / "fig2_3d_backward_orbits.png"
    fig.savefig(out_path)
    plt.close(fig)
    print(f"Saved {out_path}")


if __name__ == "__main__":
    make_fig1()
    make_fig2()
