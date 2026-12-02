"""TESS transit search over public FFI light curves (QLP or TESS-SPOC HLSP) for one sector.

For each light curve: flatten, sigma clip, BLS search, basic vetting metrics (SNR, odd/even depth
difference, secondary eclipse depth, transit count). Known TOIs and CTOIs (ExoFOP lists) are
flagged so only new signals become candidates. Results append to results/sector_<n>.jsonl, and
candidates get a diagnostic PNG for agent vetting.

Usage: python tess_search.py --sector 20 --provenance QLP --max-targets 2000 --workers 3
"""
from __future__ import annotations

import argparse
import concurrent.futures as cf
import io
import json
import os
import pathlib
import time
import traceback
import urllib.request

import numpy as np

HERE = pathlib.Path(__file__).resolve().parent
RES = HERE / "results"
CACHE = HERE / "cache"
TOI_URL = "https://exofop.ipac.caltech.edu/tess/download_toi.php?sort=toi&output=csv"
CTOI_URL = "https://exofop.ipac.caltech.edu/tess/download_ctoi.php?sort=ctoi&output=csv"
UA = {"User-Agent": "tess-transit-search/0.1"}


def known_tics() -> set[int]:
    CACHE.mkdir(exist_ok=True)
    tics: set[int] = set()
    for name, url in (("toi.csv", TOI_URL), ("ctoi.csv", CTOI_URL)):
        f = CACHE / name
        if not f.exists() or time.time() - f.stat().st_mtime > 7 * 86400:
            f.write_bytes(urllib.request.urlopen(urllib.request.Request(url, headers=UA), timeout=120).read())
        import pandas as pd
        df = pd.read_csv(f, comment="#", low_memory=False)
        col = next(c for c in df.columns if c.strip().lower() in ("tic id", "tic", "tic_id"))
        tics |= set(pd.to_numeric(df[col], errors="coerce").dropna().astype(int))
    return tics


def list_products(sector: int, provenance: str, max_targets: int):
    from astroquery.mast import Observations
    obs = Observations.query_criteria(obs_collection="HLSP", provenance_name=provenance, sequence_number=sector)
    if len(obs) == 0:
        return []
    obs = obs[:max_targets]
    prods = Observations.get_product_list(obs)
    prods = prods[[str(u).endswith(".fits") for u in prods["dataURI"]]]
    return [(str(r["dataURI"]), str(r["obs_id"])) for r in prods]


def tic_from(obs_id: str) -> int | None:
    for tok in obs_id.replace("-", "_").split("_"):
        if tok.isdigit() and len(tok) >= 7:
            return int(tok)
    return None


def analyse(uri: str, obs_id: str, known: set[int]) -> dict:
    import lightkurve as lk
    from astropy.io import fits
    from astropy.timeseries import BoxLeastSquares
    url = "https://mast.stsci.edu/api/v0.1/Download/file?uri=" + uri
    raw = urllib.request.urlopen(urllib.request.Request(url, headers=UA), timeout=120).read()
    with fits.open(io.BytesIO(raw)) as h:
        d = h[1].data
        hdr = h[0].header
        cols = d.columns.names
        t = np.array(d["TIME"], float)
        fcol = next(c for c in ("KSPSAP_FLUX", "SAP_FLUX", "PDCSAP_FLUX", "DET_FLUX") if c in cols)
        f = np.array(d[fcol], float)
        q = np.array(d["QUALITY"]) if "QUALITY" in cols else np.zeros_like(t)
        tic = int(hdr.get("TICID") or hdr.get("OBJECT", "0").split()[-1] or 0) or tic_from(obs_id)
        tmag = hdr.get("TESSMAG")
    m = np.isfinite(t) & np.isfinite(f) & (q == 0)
    t, f = t[m], f[m]
    out = {"tic": tic, "obs_id": obs_id, "tmag": tmag, "n": int(len(t)), "known": tic in known}
    if len(t) < 500:
        out["skip"] = "short"
        return out
    lc = lk.LightCurve(time=t, flux=f / np.nanmedian(f)).flatten(window_length=721).remove_outliers(sigma_upper=4, sigma_lower=20)
    t, y = lc.time.value, lc.flux.value
    span = t.max() - t.min()
    periods = np.exp(np.linspace(np.log(0.5), np.log(min(15.0, span / 2)), 6000))
    bls = BoxLeastSquares(t, y)
    r = bls.power(periods, [0.04, 0.08, 0.12, 0.2], objective="snr")
    i = int(np.argmax(r.power))
    P, t0, dur, depth = float(r.period[i]), float(r.transit_time[i]), float(r.duration[i]), float(r.depth[i])
    sde = float((r.power[i] - np.mean(r.power)) / np.std(r.power))
    st = bls.compute_stats(P, dur, t0)
    sig = float(np.std(y))
    n_tr = int(np.sum(np.array(st["per_transit_count"]) > 0))
    odd, even = st["depth_odd"], st["depth_even"]
    oe_sigma = abs(odd[0] - even[0]) / max(np.hypot(odd[1], even[1]), 1e-9)
    sec = st["depth_phased"]  # depth at phase 0.5
    snr = depth / max(sig, 1e-9) * np.sqrt(max(n_tr, 1) * dur / max(np.median(np.diff(t)), 1e-6))
    out.update(period=P, t0=t0, dur_d=dur, depth_ppm=depth * 1e6, sde=sde, snr=float(snr), n_transits=n_tr,
               odd_even_sigma=float(oe_sigma), secondary_ppm=float(sec[0] * 1e6), secondary_sigma=float(sec[0] / max(sec[1], 1e-9)))
    # variability veto: a sinusoid at P, P/2 or 2P that explains the dip means a pulsator or ellipsoidal binary
    ph = ((t - t0) / P) % 1.0
    amp = 0.0
    for k in (0.5, 1.0, 2.0):
        X = np.column_stack([np.ones_like(t), np.sin(2*np.pi*k*ph), np.cos(2*np.pi*k*ph)])
        c, *_ = np.linalg.lstsq(X, y, rcond=None)
        amp = max(amp, float(np.hypot(c[1], c[2])))
    out["sin_amp_ratio"] = amp / max(depth, 1e-9)
    edge = P < 0.6 or P > 0.95 * periods[-1]
    out["edge_period"] = bool(edge)
    out["candidate"] = bool(not out["known"] and sde > 9 and snr > 9 and n_tr >= 3 and oe_sigma < 3
                            and out["secondary_sigma"] < 3 and depth < 0.03
                            and out["sin_amp_ratio"] < 0.25 and not edge
                            and out["secondary_ppm"] < 0.3 * out["depth_ppm"])
    if out["candidate"]:
        plot(t, y, P, t0, dur, out)
    return out


def plot(t, y, P, t0, dur, out):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    ph = ((t - t0 + 0.5 * P) % P) / P - 0.5
    fig, ax = plt.subplots(3, 1, figsize=(9, 9))
    ax[0].plot(t, y, ",k"); ax[0].set_title(f"TIC {out['tic']}  P={P:.4f} d  depth={out['depth_ppm']:.0f} ppm  SNR={out['snr']:.1f}")
    w = 3 * dur / P
    ax[1].plot(ph, y, ".k", ms=1); ax[1].set_xlim(-w, w); ax[1].set_title("phase folded (transit)")
    ph2 = ((t - t0) % P) / P - 0.5
    ax[2].plot(ph2, y, ".k", ms=1); ax[2].set_xlim(-w, w); ax[2].set_title("phase 0.5 (secondary)")
    fig.tight_layout()
    (RES / "plots").mkdir(parents=True, exist_ok=True)
    fig.savefig(RES / "plots" / f"tic{out['tic']}.png", dpi=80)
    plt.close(fig)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--sector", type=int, required=True)
    ap.add_argument("--provenance", default="QLP")
    ap.add_argument("--max-targets", type=int, default=2000)
    ap.add_argument("--workers", type=int, default=3)
    a = ap.parse_args()
    RES.mkdir(exist_ok=True)
    outf = RES / f"sector_{a.sector}_{a.provenance}.jsonl"
    done = set()
    if outf.exists():
        done = {json.loads(l)["obs_id"] for l in outf.open() if l.strip()}
    known = known_tics()
    print(f"known TOI/CTOI TICs: {len(known)}", flush=True)
    prods = [p for p in list_products(a.sector, a.provenance, a.max_targets) if p[1] not in done]
    print(f"to process: {len(prods)}", flush=True)
    n_c = 0
    with cf.ProcessPoolExecutor(a.workers) as ex, outf.open("a") as fh:
        futs = {ex.submit(analyse, u, o, known): o for u, o in prods}
        for k, fu in enumerate(cf.as_completed(futs)):
            try:
                r = fu.result()
            except Exception as e:
                r = {"obs_id": futs[fu], "error": repr(e)[:300]}
            fh.write(json.dumps(r) + "\n"); fh.flush()
            n_c += bool(r.get("candidate"))
            if k % 100 == 0:
                print(f"{k}/{len(prods)} candidates {n_c}", flush=True)
    print(f"done: {len(prods)} processed, {n_c} candidates", flush=True)


if __name__ == "__main__":
    main()
