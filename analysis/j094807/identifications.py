from common import *
from astropy.time import Time
from urllib.parse import parse_qs, urlparse
import xml.etree.ElementTree as ET
from astropy.table import Table
import re


def checked_votable(path):
    tree = ET.parse(path)
    status = [
        b.get("value")
        for b in tree.findall(".//{*}INFO")
        if b.get("name") == "QUERY_STATUS"
    ]
    assert status and set(status) == {"OK"}, (path, status)
    return Table.read(path, format="votable").to_pandas()


def coverage():
    h = checked_votable(raw / "hs_dedicated_chanmaster.xml")
    field = h[h.name == "ACT-CL J0947.9-0120"].copy()
    field["obsid"] = field.DataLinkID.astype(int)
    ids = sorted(field.obsid.tolist())
    assert ids == [26947, 27216, 27217, 27218, 29218, 29327, 29410]
    assert set(field.public_date) == {60640}
    field["public_day"] = Time(field.public_date.values, format="mjd").isot
    field["observed"] = Time(field.time.values, format="mjd").isot
    a = pd.read_csv(res / "events.csv")
    assert sorted(a.obsid.unique().tolist()) == ids
    urls = pd.read_csv("prior-queries.tsv", sep="\t").set_index("file").url.to_dict()
    assoc = checked_votable(raw / "pri94_tables.xml")
    assert "csc22.observation_source" in set(assoc.table_name)
    counts = []
    for tag in ("ch", "he"):
        file = raw / f"pri94_obs_{tag}.xml"
        q = parse_qs(urlparse(urls[file.name]).query)["QUERY"][0]
        obs = [int(u) for u in re.search(r"obsid IN \(([0-9,]+)\)", q)[1].split(",")]
        assert set(ids + [29667, 30975]) <= set(obs)
        t = checked_votable(file)
        n = t.set_index("obsid").n.to_dict()
        assert n == {352: 414, 2071: 133, 2707: 411}
        for o in obs:
            role = (
                "J094807"
                if o in ids
                else "J130505" if o in (29667, 30975) else "comparison"
            )
            counts.append(
                dict(service=tag, obsid=o, role=role, entries=int(n.get(o, 0)))
            )
        field[tag + "_entries"] = [n.get(o, 0) for o in field.obsid]
    assert len(checked_votable(raw / "pri94_field.xml")) == 0
    f = save_prior(
        "coverage",
        field[
            ["obsid", "proposal", "observed", "public_day", "ch_entries", "he_entries"]
        ].sort_values("observed"),
    )
    print(f.to_string(index=False))
    save_prior("obs_counts", counts)


def desi():
    rows = []
    for cat, a, b in [
        ("zpix", "mean_fiber_ra", "mean_fiber_dec"),
        ("agngal", "target_ra", "target_dec"),
    ]:
        t = pd.read_csv(raw / f"pri94_{cat}.csv")
        assert len(t) == 2 and set(t.targetid) == {39627756991943024, 39627756991942846}
        assert (t.zwarn == 0).all() and set(t.spectype) == {"QSO"}
        if cat == "agngal":
            assert (t.agn_maskbits != 0).all()
        pos = SkyCoord(t[a], t[b], unit="deg")
        for title, x, y in [
            ("J094807", gal.ra.deg, gal.dec.deg),
            ("WHL", 147.052810, -1.316020),
            ("QSO1", 146.95910208, -1.30537384),
            ("QSO2", 146.94974264, -1.27099904),
        ]:
            d = pos.separation(SkyCoord(x, y, unit="deg")).arcsec
            match = d < 8
            assert sum(match) == int(title.startswith("QSO"))
            rows.append(
                dict(
                    catalog=cat,
                    object=title,
                    n=sum(match),
                    ra=x,
                    dec=y,
                    sep=d.min() if match.any() else np.nan,
                    z=t.z.values[match][0] if match.any() else np.nan,
                )
            )
    print(save_prior("desi", rows).round(6).to_string(index=False))


def ned():
    rows = []
    summary = []
    ref = []
    for name, tag in [("J094807", "ned"), ("J130505_IR", "orig")]:
        for kind in ("Crossids", "Classifications", "References"):
            p = raw / f"pri94_{tag}_{kind}.txt"
            tree = ET.parse(p)
            pars = {v.get("name"): v.get("value") for v in tree.findall(".//{*}PARAM")}
            assert pars["QUERY_STATUS"] == "OK"
            entries = [[v.text or "" for v in row] for row in tree.findall(".//{*}TR")]
            assert (
                len(entries)
                == int(pars["RECORDS_AVAILABLE"])
                == int(pars["RECORDS_RETURNED"])
            )
            summary.append(
                dict(
                    source=name,
                    ned=pars["TARGET"],
                    service=kind,
                    available=len(entries),
                    time=pars["QUERY_TIME"],
                )
            )
            if kind == "Classifications":
                assert len(entries) == 0
            if kind == "Crossids":
                for n, alias, phy, band in entries:
                    rows.append(dict(source=name, alias=alias, physical=phy, band=band))
            if kind == "References":
                for n, code, authors, title in entries:
                    ref.append(dict(source=name, bibcode=code, title=title))
    save_prior("ned_names", rows)
    save_prior("ned_references", ref)
    print(save_prior("ned_results", summary).to_string(index=False))


def readrow(p):
    lines = (raw / p).read_text().splitlines()
    assert not any("Error=" in v for v in lines)
    (head,) = [s for s in lines if s.startswith("_r\t")]
    (row,) = [v for v in lines if re.match(r"^\s*\d+\.\d+\t", v)]
    return dict(
        zip(head.split("\t"), [a.strip() for a in row.split("\t")], strict=True)
    )


def joined():
    out = []
    for name in (
        "pri94_wh12.tsv",
        "pri94_wh15.tsv",
        "d94_meta_found_bcg.tsv",
        "d94_meta_found_wh.tsv",
    ):
        r = readrow(name)
        pos = SkyCoord(float(r["RAJ2000"]), float(r["DEJ2000"]), unit="deg")
        sep = gal.separation(pos).arcsec
        assert abs(sep - float(r["_r"])) < 0.012
        out.append(
            dict(
                input=name,
                name=r.get("Name", r.get("WHL")),
                ra=pos.ra.deg,
                dec=pos.dec.deg,
                redshift=r.get("zph", r.get("z", r.get("zCl"))),
                arcsec=sep,
                kpc=sep * Planck18.kpc_proper_per_arcmin(z).value / 60,
            )
        )
    print(save_prior("clusters", out).round(5).to_string(index=False))
    ztf = readrow("d94_meta_found_ztf.tsv")
    port = pd.read_csv(raw / "ion_port.csv", comment="#").iloc[0]
    assert int(ztf["SourceId"]) == port.specObjID
    assert port.bpt.replace(" ", "") == ztf["Class"] and ztf["Cat"] == "SDSS-galaxy"
    assert (port.plate, port.mjd, port.fiberID) == (
        sd["plate"],
        sd["mjd"],
        sd["fiberid"],
    )
    p = SkyCoord(port.ra, port.dec, unit="deg")
    zz = SkyCoord(float(ztf["RAJ2000"]), float(ztf["DEJ2000"]), unit="deg")
    assert zz.separation(p).arcsec < 0.05
    print(
        save_prior(
            "label_link",
            [
                dict(
                    source=int(ztf["SourceId"]),
                    sloan=int(sd["specobjid"]),
                    pmf="3782-55244-0923",
                    port=port.bpt,
                    Hb_AoN=port.AoN_Hb_4861,
                    ztf_catalog=ztf["Cat"],
                    ztf_class=ztf["Class"],
                    ztf_adopted=ztf["ClassDR11"],
                    sep=zz.separation(p).arcsec,
                )
            ],
        ).to_string(index=False)
    )


def main():
    coverage()
    desi()
    ned()
    joined()


if __name__ == "__main__":
    main()
