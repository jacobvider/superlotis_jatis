import numpy as np
from pathlib import Path
import astropy.units as u

DATA_DIR = Path(__file__).parent

wv = {}
flux = {}

files = list(DATA_DIR.glob("*.dat")) + list(DATA_DIR.glob("*.flm"))

for file in files:

    if file.suffix == ".dat":
        data = np.loadtxt(file, skiprows=2)

    elif file.suffix == ".flm":
        data = np.loadtxt(file, skiprows=1)

    name = file.stem

    wv[name] = (data[:, 0] * u.AA).to(u.nm)
    flux[name] = (data[:, 1] * u.erg / (u.s * u.cm**2 * u.AA)).to(u.erg / (u.s * u.cm**2 * u.nm))