"""Compare the 2025 absorbed spectral model with eROSITA-DE DR2 survey sensitivity.

Different epochs and conversion assumptions make this a scale comparison only.
"""

import json
import numpy as np
import pandas as pd
from astropy.coordinates import SkyCoord
from astropy.table import Table
from astrometry import center, raw, res
from fold import Fit


def compare():
    f = Fit("J130505")
    params, _, _, _, S = f.fit()
    rows = []
    for cat, code, lo, hi in [("Main", "024", 0.2, 2.3), ("Hard", "023", 2.3, 5.0)]:
        t = Table.read(raw / f"dr2_J130505DR2_{cat}.xml", format="votable").to_pandas()
        t.columns = t.columns.str.lower()
        u = json.loads((raw / f"dr2_J130505{code}.json").read_text())
        assert (
            u["band"] == code
            and u["dr_survey"] == "DR2_eRASSc3"
            and u["Flag_pos"] == 0
            and u["de_sky"]
        )
        assert center.separation(SkyCoord(u["ra"], u["dec"], unit="deg")).arcsec < 0.01
        sep = center.separation(SkyCoord(t.ra, t.dec, unit="deg")).arcsec
        # S is the incident photon spectrum in units of 1e-6 photons/s/cm²/keV.
        # Integrate partially overlapping bins at the two edges.
        overlap = np.maximum(
            0, np.minimum(f.x + f.dx / 2, hi) - np.maximum(f.x - f.dx / 2, lo)
        )
        flux = (S * f.x * overlap).sum() * 1.602176634e-15
        rows.append(
            dict(
                band=cat,
                min_keV=lo,
                max_keV=hi,
                within_30_arcsec=int(sum(sep < 30)),
                nearest_arcsec=min(sep, default=np.nan),
                exposure_s=u["Exposure"],
                catalog_limit=u["UL_B"],
                Chandra_model=flux,
                limit_to_model=u["UL_B"] / flux,
            )
        )
    frame = pd.DataFrame(rows)
    frame.to_csv(res / "survey.csv", index=False)
    print(frame.to_string(index=False))
    return frame
