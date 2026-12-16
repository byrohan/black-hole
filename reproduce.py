"""Recompute J130505 from public data in a temporary workspace. No network or credentials required."""

import contextlib
import hashlib
import os
import shutil
import sys
import tempfile
from pathlib import Path
import numpy as np
import pandas as pd
from astropy.coordinates import SkyCoord
from astropy.table import Table

ROOT = Path(__file__).resolve().parent
sys.path.insert(0, str(ROOT / "analysis"))


def check_files():
    if not __debug__:
        raise SystemExit(
            "Use standard Python without -O. The numerical checks require assertions."
        )
    rows = (ROOT / "data" / "sha256.txt").read_text().splitlines()
    for line in rows:
        h, name = line.split("  ", 1)
        if hashlib.sha256((ROOT / "data" / name).read_bytes()).hexdigest() != h:
            raise ValueError(f"Checksum failed for {name}")
    print("Verified", len(rows), "input checksums.")


def check_spectra(k, raw, res):
    with np.load(res / f"spec{k}.npz") as t:
        for ext, filename, first, size in pd.read_csv(res / f"spec{k}.csv").itertuples(
            index=False, name=None
        ):
            b = (raw / filename).read_bytes()
            assert len(b) == size
            if ext.endswith("_MASK"):
                m = np.frombuffer(b, dtype=">i4").astype(float)
                assert np.array_equal(m, t[ext]) or np.array_equal(m + 2**31, t[ext])
            else:
                assert np.array_equal(
                    np.frombuffer(b, dtype=">f" + str(size // t[ext].size)),
                    t[ext].ravel(),
                    equal_nan=True,
                ), ext
    print("Verified DESI spectrum against the original byte ranges.")


def run_analysis():
    from astrometry import k, oids, raw, res, center, z, geometry, position
    from spectra import optical, xray, diff
    from lemur import verify
    from measure import run, xrb
    from figure import chart
    from survey import compare

    check_spectra(k, raw, res)
    run("J130505", k, oids)
    t = pd.read_csv(res / "J130505_counts.csv")
    v = t[
        (t.obs == "all") & (t.rad == 3) & (t.inner == 10) & (t.lo == 2) & (t.hi == 4.7)
    ].iloc[0]
    host = pd.read_csv(raw / f"k{k}_photo.csv").iloc[0]
    ratio = v.L / xrb(z, host.mass_cg, host.sfr_cg)
    assert abs(ratio - 102.943) < 0.001
    a = pd.read_csv(raw / "fp_lemur_dr1_objects.csv")
    for f in ["target", "xray"]:
        sep = center.separation(
            SkyCoord(a["ra_" + f + "_deg"], a["dec_" + f + "_deg"], unit="deg")
        ).arcsec
        print("Closest LEMUR", f, a.name.iloc[sep.argmin()], sep.min())
    assert a[a.name == "NGC4951"].obsids.item() == "29667;30975"
    for q in ["numaster", "xmmmaster", "swiftmastr", "chanmaster", "nustarssc2"]:
        d = Table.read(raw / f"fp_{q}.xml", format="votable")
        print(q, len(d))
        if q == "chanmaster":
            assert sorted(np.array(d["DataLinkID"], int).tolist()) == oids
        else:
            assert len(d) == 0
    geometry()
    position()
    optical()
    xray()
    diff()
    verify()
    compare()
    chart()
    return ratio


def main():
    check_files()
    output = ROOT / "build"
    output.mkdir(exist_ok=True)
    with tempfile.TemporaryDirectory() as td, contextlib.chdir(td):
        shutil.copytree(ROOT / "data" / "raw", "raw")
        shutil.copytree(ROOT / "data" / "spectrum", "res")
        with (output / "analysis.log").open(
            "w", encoding="utf-8"
        ) as log, contextlib.redirect_stdout(log):
            ratio = run_analysis()
        files = sorted((ROOT / "results").glob("*.csv"))
        if len(files) != 14:
            raise RuntimeError("Expected 14 reference tables")
        for p in files:
            a = pd.read_csv(p)
            b = pd.read_csv(Path("res") / p.name)
            pd.testing.assert_frame_equal(a, b, check_exact=False, rtol=2e-5, atol=3e-6)
            shutil.copyfile(Path("res") / p.name, output / p.name)
            print("Verified", p.name)
        shutil.copyfile("J130505-Candidate.png", output / "J130505.png")
        visits = pd.read_csv(output / "fp_events.csv")
        print(
            f"Confirmed {visits.on.sum()} events against {visits.bg.sum():.2f} expected background."
        )
        print(
            f"At the DESI redshift, the measured band gives {ratio:.1f} times the stellar estimate."
        )
        print("All tables matched. The figure, log and tables are in build/.")


if __name__ == "__main__":
    main()
