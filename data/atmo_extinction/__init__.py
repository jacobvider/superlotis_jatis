import numpy as np
from pathlib import Path
import astropy.units as u

DATA_DIR = Path(__file__).parent

wv = {}
extinction = {}
trans = {}

for file in DATA_DIR.glob("*.dat"):
    data = np.loadtxt(file, skiprows=2)

    name = file.stem

    wv[name] = (data[:, 0]* u.AA).to(u.nm)
    extinction[name] = data[:, 1]
    trans[name] = 10 ** (-0.4 * data[:, 1])