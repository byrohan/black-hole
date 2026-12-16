from fold import *
import json
from urllib.parse import urlparse, parse_qs
import xml.etree.ElementTree as ET
from astropy.table import Table

OBS = {26947, 29327, 27216, 27217, 29410, 27218, 29218}


def check():
    logs = pd.read_csv("prior-queries.tsv", sep="\t").set_index("file").url.to_dict()
    rows = []
    for path in sorted(raw.glob("pri94_[DE]*.xml")):
        s = path.stem[6:]
        param = parse_qs(urlparse(logs[path.name]).query)
        cat = param["CAT"][0]
        control = s.endswith("_control")
        assert s == cat + ("_control" if control else "")
        root = ET.parse(path).getroot()
        assert (
            root.find(".//TABLE").attrib["ID"] == cat
            and root.find(".//TABLEDATA") is not None
        )
        assert not any(q.get("value") == "ERROR" for q in root.iter("INFO"))
        t = Table.read(path, format="votable")
        x, y, r = [float(param[k][0]) for k in ("RA", "DEC", "SR")]
        ctr = SkyCoord(x, y, unit="deg")
        assert abs(3600 * r - 90) < 0.01
        if not control:
            assert gal.separation(ctr).arcsec < 0.001
        if control:
            assert len(t) > 0
        if len(t):
            d = ctr.separation(SkyCoord(t["ra"], t["dec"], unit="deg")).arcsec
            assert np.max(d) <= 90
            nearest = t["iauname"][np.argmin(d)]
        rows.append(
            dict(
                catalog=cat,
                control=control,
                ra=x,
                dec=y,
                radius=r * 3600,
                n=len(t),
                nearest=nearest if len(t) else None,
            )
        )
    g = save_prior("catalog", rows)
    assert (
        len(g[~g.control]) == 10 and g[~g.control].n.sum() == 0 and g.control.sum() == 2
    )
    print(g.to_string(index=False))
    rows = []
    for tag in ("DR1_eRASS1", "DR2_eRASSc3"):
        for band in ("023", "024"):
            b = json.loads((raw / f"pri94_{tag}_{band}.json").read_text())
            assert (
                b["de_sky"]
                and b["Flag_pos"] == 0
                and b["dr_survey"] == tag
                and b["band"] == band
            )
            assert (
                gal.separation(SkyCoord(b["ra"], b["dec"], unit="deg")).arcsec < 0.001
            )
            assert b["UL_S"] > 0 and b["Exposure"] > 0
            rows.append(b)
    u = save_prior("limits", rows)
    print(
        u[["dr_survey", "band", "Exposure", "UL_B", "UL_S", "Flag_pos"]].to_string(
            index=False
        )
    )
    return u


def compare(u):
    d = read("J094807")
    assert set(d.obsid) == OBS and len(d[d.r <= 3]) == 266
    assert sum((d.r <= 3) & (d.keV >= 2)) == 233
    trial = [
        {},
        dict(mode="smooth"),
        dict(mode="leak"),
        dict(lo=1.4),
        dict(step=7),
        dict(step=12),
        dict(tag="aciss_aimpt_cy26"),
        dict(r=2),
        dict(r=4.5),
        dict(zabs=0),
    ]
    rows = []
    for opt in trial:
        f = Fit("J094807", **opt)
        p, c, s, b, spec = f.fit()

        # Integrate the fitted analytic model beyond the Chandra grid. Verify on original grid.
        def photons(x):
            l = np.log(x / 3)
            val = np.exp(p[0] - p[1] * l)
            if f.mode == "smooth":
                return val * np.exp(p[2] * l * l)
            return val * (
                np.exp(-np.exp(p[2]) * opacity(x * (1 + f.zabs)))
                + (np.exp(p[3]) if f.mode == "leak" else 0.0)
            )

        assert np.allclose(photons(f.x), spec, rtol=1e-9, atol=1e-20)

        def flux(lo, hi):
            def calc(n):
                x = lo + (hi - lo) * (np.arange(n) + 0.5) / n
                return np.mean(x * photons(x)) * (hi - lo) * 1.602176634e-15

            a = calc(20000)
            assert np.isclose(a, calc(40000), rtol=1.0e-4, atol=0)
            return a

        row = dict(
            option=str(opt),
            cash=c,
            standard=flux(2.0, 4.7),
            soft=flux(0.2, 0.8) + flux(0.8, 2.3),
            hard=flux(2.3, 5.0),
            soft_above08=flux(0.8, 2.3),
        )
        for band, name in [("023", "hard"), ("024", "soft")]:
            (ul,) = u[(u.band == band) & (u.dr_survey == "DR2_eRASSc3")].UL_B
            row[name + "_factor"] = ul / row[name]
        rows.append(row)
    q = save_prior("fluxes", rows)
    assert np.isclose(q.standard.iloc[0], 2.3348941345797346e-14, rtol=0.02, atol=0)
    print(q.to_string(index=False))
    if not q[["soft_factor", "hard_factor"]].gt(1).to_numpy().all():
        print("Inspect a possible change in flux")


if __name__ == "__main__":
    compare(check())
