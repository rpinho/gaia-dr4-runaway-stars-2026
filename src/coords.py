"""
Astrometric coordinate transforms (ICRS -> Galactocentric), Milky Way
gravitational potential (3-component bulge + disk + NFW halo), full-covariance
Monte Carlo unbound probability, and 3D backward orbit integration.
"""

from __future__ import annotations

import numpy as np
from scipy.integrate import solve_ivp

# Constants
G_KPC_KMS2_MSUN = 4.30091727003628e-6  # kpc * (km/s)^2 / M_sun
KPC_PER_MYR_TO_KMS = 977.7922216807891  # 1 kpc / Myr in km/s
KMS_TO_KPC_PER_MYR = 1.0 / KPC_PER_MYR_TO_KMS
MAS_YR_KPC_TO_KMS = 4.740470463533348  # 1 mas/yr at 1 kpc in km/s

# Standard Hipparcos / Gaia ICRS -> Galactic rotation matrix (ESA)
A_G = np.array([
    [-0.0548755604162154, -0.8734370902348850, -0.4838350155487132],
    [+0.4941094278755837, -0.4448296299600112, +0.7469822444972189],
    [-0.8676661490190047, -0.1980763734312015, +0.4559837761750669],
], dtype=np.float64)

# Solar Galactocentric parameters (Gravity Collab 2018, Eilers+ 2019, Schonrich+ 2010)
R_SUN_KPC = 8.122
Z_SUN_KPC = 0.0208
V_CIRC_SUN = 229.0
U_SUN = 11.1
V_SUN_PEC = 12.24
W_SUN = 7.25
V_SUN_GC = np.array([U_SUN, V_CIRC_SUN + V_SUN_PEC, W_SUN], dtype=np.float64)

# LMC present-day Galactocentric position & velocity (Kallivayalil+ 2013, Pietrzynski+ 2019)
# Approximate Galactocentric Cartesian (kpc, km/s) in right-handed frame (+X toward GC)
LMC_POS_GC = np.array([-0.6, -41.1, -27.9], dtype=np.float64)
LMC_VEL_GC = np.array([-57.0, -226.0, 221.0], dtype=np.float64)


class MilkyWayPotential:
    """
    Axisymmetric 4-component Milky Way potential (Gala MilkyWayPotential2022-like
    calibrated to R_sun = 8.122 kpc, v_circ(R_sun) = 229 km/s):
      - Hernquist nucleus
      - Hernquist bulge
      - Miyamoto-Nagai disk
      - NFW dark matter halo
    """

    def __init__(
        self,
        m_nuc: float = 1.71e9,
        a_nuc: float = 0.07,
        m_bulge: float = 5.0e9,
        a_bulge: float = 1.0,
        m_disk: float = 6.8e10,
        a_disk: float = 3.0,
        b_disk: float = 0.28,
        m_halo_scale: float = 5.4e11,
        r_s: float = 15.62,
    ):
        self.m_nuc = m_nuc
        self.a_nuc = a_nuc
        self.m_bulge = m_bulge
        self.a_bulge = a_bulge
        self.m_disk = m_disk
        self.a_disk = a_disk
        self.b_disk = b_disk
        self.m_halo_scale = m_halo_scale
        self.r_s = r_s

    def potential(self, x: np.ndarray, y: np.ndarray, z: np.ndarray) -> np.ndarray:
        """Gravitational potential Phi(x, y, z) in (km/s)^2, with Phi(inf) = 0."""
        r = np.sqrt(x * x + y * y + z * z)
        r_safe = np.maximum(r, 1e-6)
        R2 = x * x + y * y

        phi_nuc = -G_KPC_KMS2_MSUN * self.m_nuc / (r_safe + self.a_nuc)
        phi_bulge = -G_KPC_KMS2_MSUN * self.m_bulge / (r_safe + self.a_bulge)

        zb = np.sqrt(z * z + self.b_disk * self.b_disk)
        phi_disk = -G_KPC_KMS2_MSUN * self.m_disk / np.sqrt(R2 + (self.a_disk + zb) ** 2)

        phi_halo = -G_KPC_KMS2_MSUN * self.m_halo_scale * np.log1p(r_safe / self.r_s) / r_safe
        return phi_nuc + phi_bulge + phi_disk + phi_halo

    def acceleration(self, x: np.ndarray, y: np.ndarray, z: np.ndarray) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
        """Gravitational acceleration a = -grad(Phi) in (km/s)^2 / kpc."""
        r2 = x * x + y * y + z * z
        r = np.sqrt(r2)
        r_safe = np.maximum(r, 1e-6)
        R2 = x * x + y * y

        # Hernquist nucleus + bulge: -dPhi/dr = -G M / (r + a)^2
        f_nuc = -G_KPC_KMS2_MSUN * self.m_nuc / ((r_safe + self.a_nuc) ** 2 * r_safe)
        f_bulge = -G_KPC_KMS2_MSUN * self.m_bulge / ((r_safe + self.a_bulge) ** 2 * r_safe)

        # Miyamoto-Nagai disk
        zb = np.sqrt(z * z + self.b_disk * self.b_disk)
        az = self.a_disk + zb
        denom_d = (R2 + az * az) ** 1.5
        f_disk_R = -G_KPC_KMS2_MSUN * self.m_disk / denom_d
        f_disk_z = f_disk_R * (az / zb)

        # NFW halo: dPhi/dr = G M_s [ ln(1 + r/r_s)/r^2 - 1/(r (r + r_s)) ]
        f_halo = -G_KPC_KMS2_MSUN * self.m_halo_scale * (
            np.log1p(r_safe / self.r_s) / (r_safe ** 3)
            - 1.0 / (r_safe * r_safe * (r_safe + self.r_s))
        )

        f_sph = f_nuc + f_bulge + f_halo
        ax = (f_sph + f_disk_R) * x
        ay = (f_sph + f_disk_R) * y
        az_acc = (f_sph + f_disk_z) * z
        return ax, ay, az_acc

    def v_circ(self, R: np.ndarray) -> np.ndarray:
        """Circular velocity in the midplane (z = 0) in km/s."""
        R_arr = np.asarray(R, dtype=np.float64)
        ax, _, _ = self.acceleration(R_arr, np.zeros_like(R_arr), np.zeros_like(R_arr))
        return np.sqrt(np.maximum(-R_arr * ax, 0.0))

    def v_esc(self, x: np.ndarray, y: np.ndarray, z: np.ndarray, r_trunc: float | None = None) -> np.ndarray:
        """
        Escape velocity in km/s at (x, y, z).
        If r_trunc is None, escape to infinity (Phi = 0).
        If r_trunc is provided (e.g. 200 kpc), escape to r_trunc.
        """
        phi = self.potential(x, y, z)
        if r_trunc is not None:
            phi_t = self.potential(np.asarray(r_trunc), np.asarray(0.0), np.asarray(0.0))
            return np.sqrt(np.maximum(2.0 * (phi_t - phi), 0.0))
        return np.sqrt(np.maximum(-2.0 * phi, 0.0))


DEFAULT_MW_POTENTIAL = MilkyWayPotential()
HEAVY_MW_POTENTIAL = MilkyWayPotential(m_halo_scale=8.0e11, r_s=18.0)  # heavier halo sensitivity check


def icrs_to_galactocentric(
    ra_deg: np.ndarray,
    dec_deg: np.ndarray,
    dist_kpc: np.ndarray,
    pmra_masyr: np.ndarray,
    pmdec_masyr: np.ndarray,
    rv_kms: np.ndarray,
) -> tuple[np.ndarray, np.ndarray]:
    """
    Convert ICRS astrometry + radial velocity to right-handed Galactocentric
    Cartesian position (kpc) and velocity (km/s).

    Frame convention:
      - Origin at Galactic Center
      - Sun at (-R_SUN_KPC, 0, Z_SUN_KPC)
      - +X points from Sun toward Galactic Center
      - +Y points in direction of Galactic rotation (l = 90 deg)
      - +Z points toward North Galactic Pole (b = +90 deg)
    """
    ra = np.deg2rad(np.asarray(ra_deg, dtype=np.float64))
    dec = np.deg2rad(np.asarray(dec_deg, dtype=np.float64))
    dist = np.asarray(dist_kpc, dtype=np.float64)
    pmra = np.asarray(pmra_masyr, dtype=np.float64)
    pmdec = np.asarray(pmdec_masyr, dtype=np.float64)
    rv = np.asarray(rv_kms, dtype=np.float64)

    cos_ra, sin_ra = np.cos(ra), np.sin(ra)
    cos_dec, sin_dec = np.cos(dec), np.sin(dec)

    # Unit vectors in ICRS
    r_hat = np.stack([cos_ra * cos_dec, sin_ra * cos_dec, sin_dec], axis=-1)
    p_hat = np.stack([-sin_ra, cos_ra, np.zeros_like(ra)], axis=-1)
    q_hat = np.stack([-cos_ra * sin_dec, -sin_ra * sin_dec, cos_dec], axis=-1)

    # Heliocentric position & velocity in ICRS
    pos_icrs = dist[..., None] * r_hat
    v_alpha = MAS_YR_KPC_TO_KMS * dist * pmra
    v_delta = MAS_YR_KPC_TO_KMS * dist * pmdec
    vel_icrs = rv[..., None] * r_hat + v_alpha[..., None] * p_hat + v_delta[..., None] * q_hat

    # Rotate ICRS -> Galactic heliocentric (U, V, W)
    pos_gal = np.einsum("ij,...j->...i", A_G, pos_icrs)
    vel_gal = np.einsum("ij,...j->...i", A_G, vel_icrs)

    # Tilt correction for Sun's height Z_SUN_KPC above midplane
    sin_t = Z_SUN_KPC / R_SUN_KPC
    cos_t = np.sqrt(1.0 - sin_t * sin_t)
    # Rotate around Y by +theta so Sun lies at (-R_sun, 0, z_sun)
    x_gc = cos_t * pos_gal[..., 0] + sin_t * pos_gal[..., 2] - R_SUN_KPC
    y_gc = pos_gal[..., 1]
    z_gc = -sin_t * pos_gal[..., 0] + cos_t * pos_gal[..., 2] + Z_SUN_KPC

    vx_gc = cos_t * vel_gal[..., 0] + sin_t * vel_gal[..., 2] + V_SUN_GC[0]
    vy_gc = vel_gal[..., 1] + V_SUN_GC[1]
    vz_gc = -sin_t * vel_gal[..., 0] + cos_t * vel_gal[..., 2] + V_SUN_GC[2]

    pos_gc = np.stack([x_gc, y_gc, z_gc], axis=-1)
    vel_gc = np.stack([vx_gc, vy_gc, vz_gc], axis=-1)
    return pos_gc, vel_gc


def build_astrometric_covariance(row: dict) -> tuple[np.ndarray, np.ndarray]:
    """
    Build 6D mean vector and 6x6 covariance matrix for
    [ra_deg, dec_deg, parallax_mas, pmra_masyr, pmdec_masyr, rv_kms]
    from a Gaia DR4 source dictionary.
    """
    mean = np.array([
        float(row["ra"]),
        float(row["dec"]),
        float(row["parallax"]),
        float(row["pmra"]),
        float(row["pmdec"]),
        float(row["radial_velocity"]),
    ], dtype=np.float64)

    # Gaia ra_error, dec_error are in mas; convert to deg for mean vector consistency
    deg_per_mas = 1.0 / 3_600_000.0
    sig = np.array([
        float(row.get("ra_error", 0.0) or 0.0) * deg_per_mas,
        float(row.get("dec_error", 0.0) or 0.0) * deg_per_mas,
        float(row["parallax_error"]),
        float(row["pmra_error"]),
        float(row["pmdec_error"]),
        float(row["radial_velocity_error"]),
    ], dtype=np.float64)

    corr = np.eye(6, dtype=np.float64)
    pairs = [
        (0, 1, "ra_dec_corr"),
        (0, 2, "ra_parallax_corr"),
        (0, 3, "ra_pmra_corr"),
        (0, 4, "ra_pmdec_corr"),
        (1, 2, "dec_parallax_corr"),
        (1, 3, "dec_pmra_corr"),
        (1, 4, "dec_pmdec_corr"),
        (2, 3, "parallax_pmra_corr"),
        (2, 4, "parallax_pmdec_corr"),
        (3, 4, "pmra_pmdec_corr"),
    ]
    for i, j, key in pairs:
        val = row.get(key)
        if val is not None and np.isfinite(val):
            corr[i, j] = float(val)
            corr[j, i] = float(val)

    cov = np.outer(sig, sig) * corr
    # Ensure positive semi-definiteness against minor numerical rounding
    eigvals, eigvecs = np.linalg.eigh(cov)
    eigvals = np.maximum(eigvals, 0.0)
    cov = (eigvecs * eigvals) @ eigvecs.T
    return mean, cov


def monte_carlo_unbound(
    row: dict,
    n_draws: int = 2000,
    seed: int = 42,
    potential: MilkyWayPotential = DEFAULT_MW_POTENTIAL,
    parallax_zp_offset: float = 0.0,
) -> dict:
    """
    2,000-draw full-covariance Monte Carlo for Galactocentric kinematics and
    P(v_gc > v_esc).
    parallax_zp_offset: optional global parallax zero-point offset in mas
    (subtracted from raw parallax, i.e., plx_corr = plx - zp; default 0.0).
    """
    rng = np.random.default_rng(seed)
    mean, cov = build_astrometric_covariance(row)
    draws = rng.multivariate_normal(mean, cov, size=n_draws)

    plx = draws[:, 2] - parallax_zp_offset
    valid = plx > 0.01  # reject non-positive or unphysically tiny parallaxes (< 100 kpc)
    if np.sum(valid) < 10:
        return {
            "n_valid": int(np.sum(valid)),
            "v_gc_med": np.nan,
            "v_gc_p16": np.nan,
            "v_gc_p84": np.nan,
            "r_gc_med": np.nan,
            "v_esc_med": np.nan,
            "p_unbound": 0.0,
            "p_unbound_heavy": 0.0,
            "p_unbound_200kpc": 0.0,
        }

    draws = draws[valid]
    dist_kpc = 1.0 / (draws[:, 2] - parallax_zp_offset)

    pos_gc, vel_gc = icrs_to_galactocentric(
        draws[:, 0], draws[:, 1], dist_kpc, draws[:, 3], draws[:, 4], draws[:, 5]
    )
    r_gc = np.linalg.norm(pos_gc, axis=-1)
    v_gc = np.linalg.norm(vel_gc, axis=-1)
    v_esc = potential.v_esc(pos_gc[:, 0], pos_gc[:, 1], pos_gc[:, 2])
    v_esc_200 = potential.v_esc(pos_gc[:, 0], pos_gc[:, 1], pos_gc[:, 2], r_trunc=200.0)
    v_esc_heavy = HEAVY_MW_POTENTIAL.v_esc(pos_gc[:, 0], pos_gc[:, 1], pos_gc[:, 2])

    return {
        "n_valid": int(draws.shape[0]),
        "v_gc_med": float(np.median(v_gc)),
        "v_gc_p16": float(np.percentile(v_gc, 16)),
        "v_gc_p84": float(np.percentile(v_gc, 84)),
        "r_gc_med": float(np.median(r_gc)),
        "v_esc_med": float(np.median(v_esc)),
        "v_esc_heavy_med": float(np.median(v_esc_heavy)),
        "p_unbound": float(np.mean(v_gc > v_esc)),
        "p_unbound_heavy": float(np.mean(v_gc > v_esc_heavy)),
        "p_unbound_200kpc": float(np.mean(v_gc > v_esc_200)),
        "v_rad_gc_med": float(np.median(np.sum(pos_gc * vel_gc, axis=-1) / r_gc)),
        "pos_gc_med": np.median(pos_gc, axis=0).tolist(),
        "vel_gc_med": np.median(vel_gc, axis=0).tolist(),
    }


def integrate_backward_orbit(
    pos_gc_kpc: np.ndarray,
    vel_gc_kms: np.ndarray,
    t_back_myr: float = 150.0,
    n_steps: int = 600,
    potential: MilkyWayPotential = DEFAULT_MW_POTENTIAL,
) -> dict:
    """
    Integrate a 3D orbit backward in time (from t=0 to t=-t_back_myr) in the
    Milky Way potential and compute closest approaches to:
      - Galactic Center (Sgr A*)
      - Galactic disk midplane (z = 0 crossing)
      - LMC (linear/ballistic LMC trajectory approximation over past ~100 Myr)
    """
    pos0 = np.asarray(pos_gc_kpc, dtype=np.float64)
    vel0_kpc_myr = np.asarray(vel_gc_kms, dtype=np.float64) * KMS_TO_KPC_PER_MYR
    y0 = np.concatenate([pos0, vel0_kpc_myr])

    # Acceleration conversion: (km/s)^2 / kpc -> kpc / Myr^2
    acc_scale = KMS_TO_KPC_PER_MYR ** 2

    def rhs(_t, y):
        x, y_c, z, vx, vy, vz = y
        ax, ay, az = potential.acceleration(x, y_c, z)
        return [vx, vy, vz, ax * acc_scale, ay * acc_scale, az * acc_scale]

    t_eval = np.linspace(0.0, -abs(t_back_myr), n_steps)
    sol = solve_ivp(rhs, (0.0, -abs(t_back_myr)), y0, t_eval=t_eval, method="DOP853", rtol=1e-9, atol=1e-11)

    t = sol.t  # Myr (<= 0)
    pos = sol.y[:3].T  # (n_steps, 3) kpc
    vel = sol.y[3:].T * KPC_PER_MYR_TO_KMS  # (n_steps, 3) km/s

    # Closest approach to Galactic Center (0, 0, 0)
    r_gc = np.linalg.norm(pos, axis=1)
    idx_gc = int(np.argmin(r_gc))
    d_min_gc = float(r_gc[idx_gc])
    t_gc = float(t[idx_gc])

    # Disk crossing (first z=0 crossing in the past)
    z = pos[:, 2]
    sign_changes = np.where(np.sign(z[:-1]) * np.sign(z[1:]) <= 0)[0]
    disk_cross_r = None
    disk_cross_t = None
    disk_cross_v = None
    if len(sign_changes) > 0:
        i0 = int(sign_changes[0])
        frac = abs(z[i0]) / (abs(z[i0]) + abs(z[i0 + 1]) + 1e-12)
        pos_cross = pos[i0] + frac * (pos[i0 + 1] - pos[i0])
        vel_cross = vel[i0] + frac * (vel[i0 + 1] - vel[i0])
        disk_cross_r = float(np.hypot(pos_cross[0], pos_cross[1]))
        disk_cross_t = float(t[i0] + frac * (t[i0 + 1] - t[i0]))
        disk_cross_v = float(np.linalg.norm(vel_cross))

    # Closest approach to LMC (integrate LMC backward in same MW potential)
    lmc_y0 = np.concatenate([LMC_POS_GC, LMC_VEL_GC * KMS_TO_KPC_PER_MYR])
    sol_lmc = solve_ivp(rhs, (0.0, -abs(t_back_myr)), lmc_y0, t_eval=t_eval, method="DOP853", rtol=1e-8, atol=1e-10)
    lmc_pos = sol_lmc.y[:3].T
    d_lmc = np.linalg.norm(pos - lmc_pos, axis=1)
    idx_lmc = int(np.argmin(d_lmc))
    d_min_lmc = float(d_lmc[idx_lmc])
    t_lmc = float(t[idx_lmc])

    # Classify likely origin
    if d_min_gc < 1.5 and t_gc < -0.5:
        origin = "Galactic Center (Sgr A* candidate)"
    elif d_min_lmc < 8.0 and t_lmc < -1.0:
        origin = "LMC candidate"
    elif disk_cross_r is not None and 2.0 <= disk_cross_r <= 20.0 and disk_cross_t < -0.1:
        origin = f"Galactic disk (R={disk_cross_r:.1f} kpc)"
    else:
        origin = "Halo / extragalactic / unclear"

    return {
        "t_myr": t,
        "pos_kpc": pos,
        "vel_kms": vel,
        "lmc_pos_kpc": lmc_pos,
        "d_min_gc_kpc": d_min_gc,
        "t_min_gc_myr": t_gc,
        "disk_cross_r_kpc": disk_cross_r,
        "disk_cross_t_myr": disk_cross_t,
        "disk_cross_v_kms": disk_cross_v,
        "d_min_lmc_kpc": d_min_lmc,
        "t_min_lmc_myr": t_lmc,
        "origin": origin,
    }
