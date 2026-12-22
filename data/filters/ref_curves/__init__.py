# import numpy as np
# from pathlib import Path
# import xml.etree.ElementTree as ET
# import astropy.units as u

# DATA_DIR = Path(__file__).parent

# wv = {}
# trans = {}


# def load_filter_transmission(file):
#     """
#     Load an SVO filter-only transmission curve.

#     Returns
#     -------
#     wavelength : Quantity
#         Wavelength in nm.

#     transmission : ndarray
#         Dimensionless filter transmission.
#     """
#     tree = ET.parse(file)
#     root = tree.getroot()

#     wavelength = []
#     transmission = []

#     for tr in root.findall(".//TR"):
#         td = tr.findall("TD")

#         wavelength.append(float(td[0].text))
#         transmission.append(float(td[1].text))

#     wavelength = np.array(wavelength)
#     transmission = np.array(transmission)

#     return (wavelength * u.AA).to(u.nm), transmission


# for file in DATA_DIR.glob("*_fil.xml"):
#     name = file.stem

#     wavelength, transmission = load_filter_transmission(file)

#     wv[name] = wavelength
#     trans[name] = transmission
import numpy as np
from pathlib import Path
import xml.etree.ElementTree as ET

import astropy.units as u

DATA_DIR = Path(__file__).parent

wv = {}
trans = {}


def load_filter_transmission(file, wavelength_unit=u.nm):
    """
    Load an SVO filter-only transmission curve.

    Parameters
    ----------
    file : path-like
        SVO XML file containing wavelength and transmission columns.
    wavelength_unit : astropy.units.Unit, optional
        Unit for returned wavelengths. Defaults to nm.

    Returns
    -------
    wavelength : Quantity
        Wavelength values in ``wavelength_unit``.
    transmission : ndarray
        Dimensionless filter transmission.
    """
    tree = ET.parse(file)
    root = tree.getroot()

    wavelength = []
    transmission = []

    for tr in root.findall(".//TR"):
        td = tr.findall("TD")

        wavelength.append(float(td[0].text))
        transmission.append(float(td[1].text))

    wavelength = np.asarray(wavelength)
    transmission = np.asarray(transmission)

    return (wavelength * u.AA).to(wavelength_unit), transmission


for file in DATA_DIR.glob("*_fil.xml"):
    name = file.stem

    wavelength, transmission = load_filter_transmission(file)

    wv[name] = wavelength
    trans[name] = transmission
