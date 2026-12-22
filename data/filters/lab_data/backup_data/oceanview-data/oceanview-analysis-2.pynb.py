import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from scipy.optimize import curve_fit
from scipy.integrate import simpson, trapezoid
import glob
from scipy import ndimage, datasets
from IPython.display import Image, display
import xml.etree.ElementTree as ET
import numpy as np
import matplotlib.pyplot as plt
import astropy.units as u


files = [f for f in glob.glob(r'c:\Users\jacob\oceanview-data\*.txt')]
text = [file.split('data\\')[1] for file in files]
v = '-v'
b = '-b-'
r = 'r-'
uvot = 'uvot'
ref = 'ref'
fifteen_sec = '15s'
thirty_sec = '30s'
sixty_sec = '60s'
one_min = '1minexp'
ten_sec = '10s'
spec = 'HR4D30811'
dark = 'dark'
fortyfive_sec = '45s'
knight = 'night'

knight_filter = [t for t in text if knight in t and ref not in t]
knight_filter_15s = [t for t in text if knight in t and fifteen_sec in t and ref not in t]
knight_filter_30s = [t for t in text if knight in t and thirty_sec in t and ref not in t]
knight_filter_60s = [t for t in text if knight in t and sixty_sec in t and ref not in t]

v_filter = [t for t in text if v in t and ref not in t]
v_filter_15s = [t for t in text if v in t and fifteen_sec in t and ref not in t]
v_filter_30s = [t for t in text if v in t and thirty_sec in t and ref not in t]
v_filter_60s = [t for t in text if v in t and sixty_sec in t and ref not in t]

b_filter = [t for t in text if b in t and ref not in t]
b_filter_30s = [t for t in text if b in t and thirty_sec in t and ref not in t]
b_filter_60s = [t for t in text if b in t and sixty_sec in t and ref not in t]

r_filter = [t for t in text if r in t and ref not in t]
r_filter_15s = [t for t in text if r in t in t and fifteen_sec in t and ref not in t]
r_filter_30s = [t for t in text if r in t in t and thirty_sec in t and ref not in t]
r_filter_60s = [t for t in text if r in t in t and sixty_sec in t and ref not in t]

uvot_filter = [t for t in text if uvot in t and ref not in t]
uvot_filter_10s = [t for t in text if uvot in t and ten_sec in t and ref not in t]
uvot_filter_30s = [t for t in text if uvot in t and thirty_sec in t and ref not in t]
uvot_filter_45s = [t for t in text if uvot in t and fortyfive_sec in t and ref not in t]
uvot_filter_60s = [t for t in text if uvot in t and sixty_sec in t and ref not in t] + [t for t in text if uvot in t and one_min in t and ref not in t]

uvot_ref = [t for t in text if uvot in t and ref in t]
uvot_ref_10s = [t for t in text if uvot in t and ten_sec in t and ref in t]
uvot_ref_15s = [t for t in text if uvot in t and fifteen_sec in t and ref in t]
uvot_ref_30s = [t for t in text if uvot in t and thirty_sec in t and ref in t]
uvot_ref_45s = [t for t in text if uvot in t and fortyfive_sec in t and ref in t]
uvot_ref_60s = [t for t in text if uvot in t and sixty_sec in t and ref in t]

knight_ref = [t for t in text if knight in t and ref in t]
knight_ref_15s = [t for t in text if knight in t and fifteen_sec in t and ref in t]
knight_ref_30s = [t for t in text if knight in t and thirty_sec in t and ref in t]
knight_ref_60s = [t for t in text if knight in t and sixty_sec in t and ref in t]

v_ref = [t for t in text if v in t and ref in t]
v_ref_15s = [t for t in text if v in t and fifteen_sec in t and ref in t]
v_ref_30s = [t for t in text if v in t and thirty_sec in t and ref in t]
v_ref_60s = [t for t in text if v in t and sixty_sec in t and ref in t]

r_ref = [t for t in text if r in t and ref in t]
r_ref_15s = [t for t in text if r in t and fifteen_sec in t and ref in t]
r_ref_30s = [t for t in text if r in t and thirty_sec in t and ref in t]
r_ref_60s = [t for t in text if r in t and sixty_sec in t and ref in t]

b_ref = [t for t in text if b in t and ref in t]
b_ref_15s = [t for t in text if b in t and fifteen_sec in t and ref in t]
b_ref_30s = [t for t in text if b in t and thirty_sec in t and ref in t]
b_ref_60s = [t for t in text if b in t and sixty_sec in t and ref in t]

dark_60s = [t for t in text if dark in t and sixty_sec in t and ref not in t]
dark_45s = [t for t in text if dark in t and fortyfive_sec in t and ref not in t]
dark_30s = [t for t in text if dark in t and thirty_sec in t and ref not in t]
dark_15s = [t for t in text if dark in t and fifteen_sec in t and ref not in t]




