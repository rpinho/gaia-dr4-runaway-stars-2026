"""
Lightweight TAP query helpers for ESA Gaia DR4, SIMBAD, VizieR, and arXiv.
"""

from __future__ import annotations

import time
import xml.etree.ElementTree as ET
import requests
import pandas as pd

GAIA_TAP_SYNC = "https://gea.esac.esa.int/tap-server/tap/sync"
GAIA_TAP_ASYNC = "https://gea.esac.esa.int/tap-server/tap/async"
SIMBAD_TAP_SYNC = "https://simbad.harvard.edu/simbad/sim-tap/sync"
VIZIER_TAP_SYNC = "https://tapvizier.cds.unistra.fr/TAPVizieR/tap/sync"
ARXIV_API = "http://export.arxiv.org/api/query"


def _tap_json_to_df(payload: dict) -> pd.DataFrame:
    cols = [m["name"] for m in payload.get("metadata", [])]
    data = payload.get("data", [])
    return pd.DataFrame(data, columns=cols)


def query_gaia_sync(adql: str, timeout: int = 120) -> pd.DataFrame:
    """Run a synchronous ADQL query against ESA Gaia TAP."""
    r = requests.post(
        GAIA_TAP_SYNC,
        data={"REQUEST": "doQuery", "LANG": "ADQL", "FORMAT": "json", "QUERY": adql},
        timeout=timeout,
    )
    r.raise_for_status()
    return _tap_json_to_df(r.json())


def query_gaia_async(adql: str, poll_sec: float = 3.0, max_wait_sec: int = 300) -> pd.DataFrame:
    """Run an asynchronous ADQL query against ESA Gaia TAP (for large full-sky scans)."""
    r = requests.post(
        GAIA_TAP_ASYNC,
        data={
            "REQUEST": "doQuery",
            "LANG": "ADQL",
            "FORMAT": "json",
            "PHASE": "RUN",
            "QUERY": adql,
        },
        allow_redirects=False,
        timeout=60,
    )
    if r.status_code not in (303, 302, 200):
        r.raise_for_status()
    job_url = r.headers.get("Location")
    if not job_url:
        raise RuntimeError(f"Async TAP did not return Location header: {r.status_code} {r.text[:300]}")

    t0 = time.time()
    consecutive_5xx = 0
    while time.time() - t0 < max_wait_sec:
        try:
            pr = requests.get(f"{job_url}/phase", timeout=30)
            if pr.status_code >= 500:
                consecutive_5xx += 1
                if consecutive_5xx > 5:
                    pr.raise_for_status()
                time.sleep(poll_sec * 2)
                continue
            pr.raise_for_status()
            consecutive_5xx = 0
        except requests.RequestException:
            consecutive_5xx += 1
            if consecutive_5xx > 5:
                raise
            time.sleep(poll_sec * 2)
            continue
        phase = pr.text.strip().upper()
        if phase == "COMPLETED":
            res = requests.get(f"{job_url}/results/result", timeout=120)
            res.raise_for_status()
            return _tap_json_to_df(res.json())
        if phase in ("ERROR", "ABORTED"):
            err = requests.get(f"{job_url}/error", timeout=30).text
            raise RuntimeError(f"Gaia TAP async job {phase}: {err[-800:]}")
        time.sleep(poll_sec)
    raise TimeoutError(f"Gaia TAP async job timed out after {max_wait_sec}s: {job_url}")


def query_simbad_sync(adql: str, timeout: int = 45) -> pd.DataFrame:
    r = requests.post(
        SIMBAD_TAP_SYNC,
        data={"REQUEST": "doQuery", "LANG": "ADQL", "FORMAT": "json", "QUERY": adql},
        timeout=timeout,
    )
    r.raise_for_status()
    return _tap_json_to_df(r.json())


def query_vizier_cone(ra_deg: float, dec_deg: float, radius_arcsec: float, catalog: str, timeout: int = 30) -> pd.DataFrame:
    """Query a specific VizieR table around (ra, dec) via TAPVizieR."""
    adql = f"""
    SELECT TOP 10 *
    FROM "{catalog}"
    WHERE 1=CONTAINS(POINT('ICRS', RAJ2000, DEJ2000), CIRCLE('ICRS', {ra_deg:.6f}, {dec_deg:.6f}, {radius_arcsec/3600.0:.6f}))
    """
    r = requests.post(
        VIZIER_TAP_SYNC,
        data={"REQUEST": "doQuery", "LANG": "ADQL", "FORMAT": "json", "QUERY": adql},
        timeout=timeout,
    )
    r.raise_for_status()
    return _tap_json_to_df(r.json())


def search_arxiv(query_str: str, max_results: int = 5, timeout: int = 20) -> list[dict]:
    r = requests.get(
        ARXIV_API,
        params={"search_query": query_str, "start": 0, "max_results": max_results},
        timeout=timeout,
    )
    r.raise_for_status()
    root = ET.fromstring(r.text)
    ns = {"atom": "http://www.w3.org/2005/Atom"}
    out = []
    for entry in root.findall("atom:entry", ns):
        title = (entry.findtext("atom:title", "", ns) or "").strip().replace("\n", " ")
        aid = (entry.findtext("atom:id", "", ns) or "").strip()
        pub = (entry.findtext("atom:published", "", ns) or "").strip()[:10]
        out.append({"id": aid, "published": pub, "title": title})
    return out
