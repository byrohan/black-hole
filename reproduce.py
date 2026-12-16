"""Recompute all three candidates from archived observations. No network or credentials required."""

import contextlib
import hashlib
import shutil
import sys
import subprocess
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


def analyze_j130505():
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


def verify_tables(
    reference, generated, count, *, recursive=False, rtol=1e-6, atol=1e-8
):
    """Check the numerical outputs, including small physical units and exact event counts."""
    files = sorted(reference.rglob("*.csv") if recursive else reference.glob("*.csv"))
    if len(files) != count:
        raise RuntimeError(f"Expected {count} reference tables in {reference}")
    for path in files:
        rel = path.relative_to(reference)
        a = pd.read_csv(path)
        b = pd.read_csv(generated / rel)
        pd.testing.assert_frame_equal(a, b, check_exact=False, rtol=rtol, atol=atol)
        for col in a.select_dtypes(include=["integer", "bool"]).columns:
            pd.testing.assert_series_equal(a[col], b[col], check_exact=True)
        for col in (
            "flux",
            "fluerr",
            "standard",
            "hard",
            "soft",
            "soft_above08",
            "UL_B",
            "UL_S",
        ):
            if col in a and a[col].dtype.kind == "f":
                np.testing.assert_allclose(a[col], b[col], rtol=rtol, atol=1e-22)
        print("Verified", path.relative_to(ROOT / "results"))


def j094807(output):
    # Keep this pipeline's local modules isolated from the original J130505 modules.
    data = ROOT / "data" / "j094807"
    with tempfile.TemporaryDirectory() as td:
        temp = Path(td)
        for name in ("raw", "match"):
            shutil.copytree(data / name, temp / name)
        for log in data.glob("*.tsv"):
            shutil.copy(log, temp)
        for shared in (
            "aciss_2am_cy26.arf",
            "aciss_2am_cy26.rmf",
            "aciss_aimpt_cy26.arf",
        ):
            shutil.copy(ROOT / "data" / "raw" / shared, temp / "raw")
        with (output / "J094807.log").open("w", encoding="utf-8") as log:
            subprocess.run(
                [sys.executable, str(ROOT / "analysis" / "j094807" / "run.py")],
                cwd=temp,
                stdout=log,
                check=True,
            )
        verify_tables(ROOT / "results" / "J094807", temp / "res", 38, recursive=True)
        shutil.copytree(temp / "res", output / "J094807", dirs_exist_ok=True)
        shutil.copyfile(temp / "J094807.png", output / "J094807.png")


def j130505(output):
    with tempfile.TemporaryDirectory() as td, contextlib.chdir(td):
        shutil.copytree(ROOT / "data" / "raw", "raw")
        shutil.copytree(ROOT / "data" / "spectrum", "res")
        with (output / "analysis.log").open(
            "w", encoding="utf-8"
        ) as log, contextlib.redirect_stdout(log):
            ratio = analyze_j130505()
        verify_tables(ROOT / "results", Path("res"), 14, rtol=2e-5, atol=3e-6)
        for path in (ROOT / "results").glob("*.csv"):
            shutil.copyfile(Path("res") / path.name, output / path.name)
        shutil.copyfile("J130505-Candidate.png", output / "J130505.png")
        print(
            f"At the DESI redshift, J130505 gives {ratio:.1f} times the stellar estimate."
        )


def j061547(output):
    data = ROOT / "data" / "j061547"
    with tempfile.TemporaryDirectory() as td:
        temp = Path(td)
        for name in ("raw", "match"):
            shutil.copytree(data / name, temp / name)
        with (output / "J061547.log").open("w", encoding="utf-8") as log:
            subprocess.run(
                [sys.executable, str(ROOT / "analysis" / "j061547" / "run.py")],
                cwd=temp,
                stdout=log,
                check=True,
            )
        # Iterative fits can settle at slightly different points on other machines.
        verify_tables(ROOT / "results" / "J061547", temp / "res", 13, rtol=1e-2)
        shutil.copytree(temp / "res", output / "J061547", dirs_exist_ok=True)
        shutil.copyfile(temp / "J061547.png", output / "J061547.png")


def main():
    from combined import combine

    check_files()
    output = ROOT / "build"
    output.mkdir(exist_ok=True)
    j094807(output)
    j130505(output)
    j061547(output)
    combine(output / "J094807", output, output / "combined")
    verify_tables(ROOT / "results" / "combined", output / "combined", 2)
    print("All 67 result tables matched. The figures, logs and tables are in build/.")


if __name__ == "__main__":
    main()
