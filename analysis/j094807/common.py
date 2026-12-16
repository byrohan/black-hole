from pathlib import Path
import numpy as np, pandas as pd
from astropy.io import fits
from astropy.coordinates import SkyCoord
from astropy.wcs import WCS
from astropy.cosmology import Planck18
from scipy.stats import chi2, binom

raw = Path("raw")
res = Path("res")
res.mkdir(exist_ok=True)
obs = [26947, 29327, 27216, 27217, 29410, 27218, 29218]
spec = raw / "hs_spec-3782-55244-0923.fits"
sd = fits.getdata(spec, 2)[0]
z = float(sd["Z"])
ls = pd.read_csv(raw / "hs_v10_84.csv").query("ls_id==10995455760532404").iloc[0]
gal = SkyCoord(ls.ra, ls.dec, unit="deg")
sloan = SkyCoord(sd["PLUG_RA"], sd["PLUG_DEC"], unit="deg")
peak = pd.read_csv("match/screen.csv").query("uid==570003").iloc[0]
orig = SkyCoord(peak.ra, peak.dec, unit="deg")


def save(name, t):
    t = pd.DataFrame(t)
    t.to_csv(res / (name + ".csv"), index=False)
    return t


def save_prior(name, t):
    (res / "prior").mkdir(exist_ok=True)
    return save("prior/" + name, t)
