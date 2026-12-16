from common import *
from astropy.table import Table
from astropy import units as u
import re
from urllib.parse import urlparse, parse_qs
import blind

first = {"csc": 8, "xmmssc": 10, "cxogsgsrc": 8, "morx": 8, "swiftlsxps": 12}
more = {
    "milliquas": 5,
    "allwiseagn": 5,
    "w2ragncat": 5,
    "erass1main": 25,
    "nustarssc2": 35,
    "xmmstack": 12,
    "swift2sxps": 15,
}


def coord(t):
    return SkyCoord(t.ra.values, t.dec.values, unit="deg")


def readxml(p):
    b = p.read_bytes()
    assert b'value="ERROR"' not in b and b"OVERFLOW" not in b
    return Table.read(p, format="votable").to_pandas()


def screen():
    import json

    region = json.loads((raw / "hs_lemur_info.json").read_text())
    assert sorted(region["obsids"]) == sorted(obs) and region["regions"] == []
    l = pd.read_csv(raw / "fp_lemur_dr1_obsids.csv")
    assert set(l.loc[l.name == "ACT-CLJ09479-0120", "obsid"]) == set(obs)
    t = blind.find(blind.archives[blind.archives.field == 57])
    j = t.loc[t.id == 3].iloc[0]
    for k in ["on", "off", "top", "second", "ra", "dec", "exposure", "inner"]:
        assert np.isclose(j[k], peak[k], rtol=1.0e-10)
    print("Blind image counts", j.on, j.off)
    data = pd.read_csv("match/screen.csv").sort_values("uid").reset_index(drop=True)
    logs = pd.read_csv("queries.tsv", sep="\t").set_index("file")
    clear = np.ones(len(data), bool)
    a = []
    for cat, r in {**first, **more}.items():
        g = data if cat in first else data[data.fresh_unique].reset_index(drop=True)
        n = 24 if cat in first else 22
        tables = []
        for k in range(0, len(g), n):
            f = f"main_{cat}_{k//24:02}.xml" if cat in first else f"hs_cat{cat}_{k}.xml"
            rows = readxml(raw / f)
            if cat in more:
                assert len(rows) < 300
            if len(rows):
                tables.append(rows)
            sql = parse_qs(urlparse(logs.at[f, "url"]).query)["QUERY"][0]
            assert "FROM " + cat + " WHERE" in sql
            boxes = re.findall(
                r"ra BETWEEN ([-.\d]+) AND ([-.\d]+) AND dec BETWEEN ([-.\d]+) AND ([-.\d]+)",
                sql,
            )
            block = g.iloc[k : k + n]
            assert len(boxes) == len(block)
            for row, box in zip(block.itertuples(), boxes):
                x1, x2, y1, y2 = map(float, box)
                assert (
                    min(row.ra - x1, x2 - row.ra) * np.cos(np.deg2rad(row.dec)) * 3600
                    > r
                )
                assert min(row.dec - y1, y2 - row.dec) * 3600 > r
        nearby = np.zeros(len(g), bool)
        if tables:
            q = pd.concat(tables, ignore_index=True)
            _, d, _ = coord(g).match_to_catalog_sky(coord(q))
            nearby = d.arcsec <= r
        if cat in first:
            clear &= ~nearby
        else:
            data.loc[data.fresh_unique, cat] = nearby
        a.append(
            dict(
                catalog=cat,
                radius=r,
                sample=len(g),
                matches=nearby.sum(),
                target=nearby[np.flatnonzero(g.uid == 570003)[0]],
            )
        )
    assert np.all(data.clear == clear)
    data = data[data.keep & clear].copy()
    pos = pd.read_csv("match/positive.csv")
    data["prior_mask"] = data.uid.isin(pos.uid)
    data["other_clear"] = ~data[list(more)].any(axis=1) & ~data.prior_mask
    assert (
        len(data) == 132
        and data.other_clear.sum() == 82
        and data.loc[data.uid == 570003, "other_clear"].all()
    )
    for cat in ["efedsmain", "efedshard", "erass1main", "erass1hard"]:
        f = raw / f"hs_dedicated_{cat}.xml"
        assert len(readxml(f)) == 0
    for cat in ["mq", "wise", "g", "x"]:
        lines = (raw / f"hs_z{cat}570003.tsv").read_text().splitlines()
        assert any(l.startswith("#Title") for l in lines) and not any(
            l.strip() and not l.startswith("#") for l in lines
        )
    assert len(pd.read_csv(raw / "hs_sim570003.csv")) == 0
    assert "0 bibcodes found" in (raw / "prior_obshs570003.html").read_text()
    print(save("catalogs", a).to_string(index=False))
    short = pd.concat(
        [
            pd.read_csv(f)
            for f in sorted(raw.glob("hs_vsdss_*.csv"))
            if len(pd.read_csv(f))
        ],
        ignore_index=True,
    )
    j, d, _ = coord(short).match_to_catalog_sky(coord(data))
    short["uid"] = data.uid.to_numpy()[j]
    short["sep"] = d.arcsec
    save("short", short)
    print(short.groupby("class").sep.agg(["count", "min", "max"]))
    return save(
        "screened",
        data[
            ["uid", "field", "ra", "dec", "on", "prior_mask", "other_clear"]
            + list(more)
        ],
    )


if __name__ == "__main__":
    screen()
