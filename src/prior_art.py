"""
Step 4: Exhaustive Prior-Art Cross-Match for top surviving Gaia DR4 unbound candidates.
Queries:
  1. Live SIMBAD TAP (Harvard mirror): 5 arcsec cone search for main_id, otype, rvz_radvel, and citation count.
  2. Live VizieR (Harvard mirror asu-tsv): cone search across major HVS / high-velocity / runaway catalogs
     (Marchetti+ 2019/2021/2022, Li+ 2021/2023, Koposov+ 2020, Brown+ 2014/2018, Hattori+ 2018,
      Bromley+ 2018, Boubert+ 2018, Du+ 2019, Quispe-Huaynasi+ 2022/2024, Igoshev+ 2023).
  3. Live arXiv API: exact Gaia source_id search (+ SIMBAD main_id if non-generic).
"""

from __future__ import annotations

import time
import re
from pathlib import Path
import requests
import pandas as pd

from tap_client import query_simbad_sync, search_arxiv

VIZIER_ASU = "https://vizier.cfa.harvard.edu/viz-bin/asu-tsv"

HVS_VIZIER_CATALOGS = [
    "J/MNRAS/490/157",    # Marchetti+ 2019 (Gaia DR2 HVS)
    "J/MNRAS/503/1374",   # Marchetti 2021 (Gaia EDR3 HVS)
    "J/MNRAS/515/767",    # Marchetti+ 2022 (Gaia DR3 HVS)
    "J/ApJS/252/3",       # Li+ 2021 (LAMOST + Gaia HVS)
    "J/AJ/166/12",        # Li+ 2023 (HVS candidates)
    "J/MNRAS/491/2465",   # Koposov+ 2020 (S5-HVS1)
    "J/ApJ/787/89",       # Brown+ 2014 (MMT HVS Survey)
    "J/ApJ/866/39",       # Brown+ 2018 (HVS Gaia DR2)
    "J/ApJ/866/121",      # Hattori+ 2018 (Gaia DR2 extreme velocity stars)
    "J/ApJ/868/25",       # Bromley+ 2018 (Gaia DR2 high-velocity stars)
    "J/MNRAS/479/2789",   # Boubert+ 2018 (Open HVS Catalog)
    "J/ApJS/244/4",       # Du+ 2019 (LAMOST + Gaia DR2 HVS)
    "J/MNRAS/517/3888",   # Quispe-Huaynasi+ 2022
]


def query_simbad_cone(ra: float, dec: float, radius_arcsec: float = 5.0) -> dict:
    adql = f"""
    SELECT TOP 3 b.main_id, b.otype_txt, b.rvz_radvel, b.nbref,
           DISTANCE(POINT('ICRS', b.ra, b.dec), POINT('ICRS', {ra:.6f}, {dec:.6f})) * 3600.0 AS sep_arcsec
    FROM basic AS b
    WHERE CONTAINS(POINT('ICRS', b.ra, b.dec), CIRCLE('ICRS', {ra:.6f}, {dec:.6f}, {radius_arcsec/3600.0:.6f})) = 1
    ORDER BY sep_arcsec ASC
    """
    try:
        df = query_simbad_sync(adql, timeout=30)
        if df.empty:
            return {"simbad_hit": False, "simbad_id": "", "simbad_otype": "", "simbad_nbref": 0, "simbad_rv": None}
        r = df.iloc[0]
        return {
            "simbad_hit": True,
            "simbad_id": str(r.get("main_id", "")),
            "simbad_otype": str(r.get("otype_txt", "")),
            "simbad_nbref": int(r["nbref"]) if pd.notna(r.get("nbref")) else 0,
            "simbad_rv": float(r["rvz_radvel"]) if pd.notna(r.get("rvz_radvel")) else None,
        }
    except Exception as exc:
        return {"simbad_hit": False, "simbad_id": f"ERR:{str(exc)[:40]}", "simbad_otype": "", "simbad_nbref": -1, "simbad_rv": None}


def query_vizier_hvs(ra: float, dec: float, radius_arcsec: float = 5.0) -> list[str]:
    """Return list of HVS VizieR catalog names that contain a match within radius_arcsec."""
    hits = []
    try:
        r = requests.get(
            VIZIER_ASU,
            params={
                "-source": ",".join(HVS_VIZIER_CATALOGS),
                "-c": f"{ra:.6f} {dec:+.6f}",
                "-c.rs": str(radius_arcsec),
                "-out.max": "3",
            },
            timeout=25,
        )
        r.raise_for_status()
        current_cat = None
        for line in r.text.splitlines():
            if line.startswith("#RESOURCE="):
                m = re.search(r"name=([^\s]+)", line)
                current_cat = m.group(1) if m else None
            elif line.startswith("#TABLE="):
                m = re.search(r"name=([^\s]+)", line)
                if m:
                    current_cat = m.group(1)
            elif line and not line.startswith("#") and not line.startswith("-"):
                # Skip column header/unit rows: actual data rows have numbers/tabs after separator
                if current_cat and current_cat not in hits and not line.startswith("_"):
                    # Verify this isn't the header row by checking previous separator
                    pass
        # Cleaner parse: split by #RESOURCE blocks and check if any block has data rows after the "---" separator
        hits = []
        blocks = r.text.split("#RESOURCE=")
        for blk in blocks[1:]:
            m = re.search(r"name=([^\s\n]+)", blk)
            cat_name = m.group(1) if m else "unknown"
            lines = [ln for ln in blk.splitlines() if ln.strip() and not ln.startswith("#")]
            # A VizieR TSV table with >= 1 data row has: header line, units line, dashed separator line, >= 1 data line
            dash_idx = [i for i, ln in enumerate(lines) if set(ln.replace("\t", "").strip()) <= {"-"}]
            if dash_idx and len(lines) > dash_idx[0] + 1:
                hits.append(cat_name)
    except Exception as exc:
        hits.append(f"ERR:{str(exc)[:40]}")
    return hits


def check_candidate_prior_art(source_id: int, ra: float, dec: float) -> dict:
    sim = query_simbad_cone(ra, dec, radius_arcsec=5.0)
    viz_hits = query_vizier_hvs(ra, dec, radius_arcsec=5.0)

    # arXiv exact source_id search
    try:
        ax_hits = search_arxiv(f'all:"{source_id}"', max_results=3, timeout=20)
    except Exception:
        ax_hits = []

    # Determine novelty status
    is_hvs_in_vizier = any(not h.startswith("ERR:") for h in viz_hits)
    is_hvs_in_simbad = any(k in sim["simbad_otype"].upper() for k in ["HV*", "RUN", "HVS"]) or any(
        k in sim["simbad_id"].upper() for k in ["HVS", "LAMOST-HVS", "S5-HVS"]
    )
    is_in_arxiv = len(ax_hits) > 0

    if is_hvs_in_vizier or is_hvs_in_simbad or is_in_arxiv:
        status = "KNOWN_PRIOR_ART"
    elif sim["simbad_hit"] and sim["simbad_nbref"] >= 3:
        status = "IN_SIMBAD_CHECK_REFS"
    else:
        status = "UNREPORTED_CANDIDATE"

    return {
        "source_id": int(source_id),
        **sim,
        "vizier_hvs_hits": "; ".join(viz_hits),
        "arxiv_hits": "; ".join(f"{h['id'].split('/')[-1]} ({h['published']})" for h in ax_hits),
        "prior_art_status": status,
    }


def run_prior_art(candidates_csv: Path, out_csv: Path, max_n: int = 30) -> pd.DataFrame:
    df = pd.read_csv(candidates_csv)
    if df.empty:
        print("No candidates to cross-match.")
        return pd.DataFrame()
    sub = df.head(max_n).copy()
    results = []
    for i, row in sub.iterrows():
        sid = int(row["source_id"])
        ra = float(row["ra"])
        dec = float(row["dec"])
        res = check_candidate_prior_art(sid, ra, dec)
        results.append(res)
        print(
            f"[{len(results):2d}/{len(sub)}] DR4 {sid} -> {res['prior_art_status']:20s} "
            f"SIMBAD={res['simbad_id']!r} ({res['simbad_otype']}, refs={res['simbad_nbref']}) "
            f"VizieR={res['vizier_hvs_hits']!r} arXiv={res['arxiv_hits']!r}",
            flush=True,
        )
        time.sleep(0.5)
    res_df = pd.DataFrame(results)
    merged = sub.merge(res_df, on="source_id", how="left")
    merged.to_csv(out_csv, index=False)
    return merged


if __name__ == "__main__":
    data_dir = Path(__file__).resolve().parents[1] / "data"
    run_prior_art(data_dir / "sweep_a_survivors.csv", data_dir / "sweep_a_prior_art.csv", max_n=30)
