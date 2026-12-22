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


wv = np.loadtxt(dark_30s[0], skiprows=14)[:,0] * u.nm
wv_AA = wv.to(u.AA)

d_15s = np.loadtxt(dark_15s[2], skiprows=14)[:,1]
d_30s = np.loadtxt(dark_30s[2], skiprows=14)[:,1]
d_45s = np.loadtxt(dark_45s[2], skiprows=14)[:,1]
d_60s = np.loadtxt(dark_60s[2], skiprows=14)[:,1]

# Import reference transmission curves for chroma filters (B-Bessell, V-Bessell, R-Sloan)
def calc_transmission(filter, ref, dark):
    subtracted_filters = []
    subtracted_refs = []
    avg_filter = np.zeros_like(np.loadtxt(filter[0], skiprows=14)[:, 1])
    for i in range(len(filter)):
        subtracted_filter = np.loadtxt(filter[i], skiprows=14)[:, 1] - dark
        subtracted_filters.append(subtracted_filter)
        avg_filter += subtracted_filter
    avg_filter /= len(subtracted_filters)
    avg_fmed = ndimage.median_filter(avg_filter, size=40)

    avg_ref = np.zeros_like(np.loadtxt(ref[0], skiprows=14)[:, 1])
    for i in range(len(ref)):
        subtracted_ref = np.loadtxt(ref[i], skiprows=14)[:, 1] - dark
        subtracted_refs.append(subtracted_ref)
        avg_ref += subtracted_ref
    avg_ref /= len(subtracted_refs)
    avg_rmed = ndimage.median_filter(avg_ref, size=40)

    trans_med = [avg_fmed[i] / avg_rmed[i] for i in range(len(wv))]

    return trans_med

# Import reference transmission curves for chroma filters (B-Bessell, V-Bessell, R-Sloan)
def calc_chroma(file):
    data = np.loadtxt(file)
    wavelengths = data[:, 0] * u.nm
    transmissions = data[:, 1]
    return wavelengths, transmissions

# Import reference transmission curves for chroma filters (B-Bessell, V-Bessell, R-Sloan)
def calc_svo(input):
    tree_u = ET.parse(input)  
    root_u = tree_u.getroot()
    wavelengths_u = [] 
    transmissions_u = []

    for tr in root_u.findall('.//TR'):
        tds = tr.findall('TD')
        wavelength = float(tds[0].text) 
        transmission = float(tds[1].text)
        wavelengths_u.append(wavelength)
        transmissions_u.append(transmission)

    wavelengths_u = np.array(wavelengths_u)
    transmissions_u = np.array(transmissions_u)
    return transmissions_u, wavelengths_u

#calculate average transmission curve for two filters tested in the lab
def calc_avg_transmission(filter1, ref1, dark1, filter2, ref2, dark2):
    trans_med1 = calc_transmission(filter1, ref1, dark1)
    trans_med2 = calc_transmission(filter2, ref2, dark2)
    avg_trans = [(trans_med1[i] + trans_med2[i])/2 for i in range(len(wv))]
    return avg_trans


#plot transmission curve for lab data
def plot_transmission(filter, ref, dark, wv1, wv2, label, color, ls):
    wv_AA = wv.to(u.AA)
    trans_med = calc_transmission(filter, ref, dark)
    index1 = np.abs(wv_AA.value - wv1).argmin()
    index2 = np.abs(wv_AA.value - wv2).argmin()
    plt.plot(wv_AA[index1:index2], trans_med[index1:index2], label=label, color=color, linestyle=ls)

#plot reference transmission curves for chroma filters
def plot_chroma_curves(file, wv1, wv2, label, color, ls):
    wavelengths, transmissions = calc_chroma(file)
    wv_AA = wavelengths.to(u.AA)
    index1 = np.abs(wv_AA.value - wv1).argmin()
    index2 = np.abs(wv_AA.value - wv2).argmin()
    plt.plot(wv_AA[index1:index2], transmissions[index1:index2], color = color, label = label, linestyle = ls)

#plot reference transmission curve for svo data
def plot_svo(input, wv1, wv2, color, label, ls):
    transmissions_u, wavelengths_u = calc_svo(input)
    wavelengths_u = np.array(wavelengths_u)
    transmissions_u = np.array(transmissions_u)
    index1 = np.abs(wavelengths_u - wv1).argmin()
    index2 = np.abs(wavelengths_u - wv2).argmin()
    plt.plot(wavelengths_u[index1:index2], transmissions_u[index1:index2], color = color, label= label, linestyle = ls)

#plot average transmission curve for two filters tested in the lab
def plot_avg_trans(filter1, ref1, dark1, filter2, ref2, dark2, wv1, wv2, label, color, ls):
    wv_AA = wv.to(u.AA)
    avg = calc_avg_transmission(filter1, ref1, dark1, filter2, ref2, dark2)
    index1 = np.abs(wv_AA.value - wv1).argmin()
    index2 = np.abs(wv_AA.value - wv2).argmin()
    plt.plot(wv_AA[index1:index2], avg[index1:index2], label=label, color=color, linestyle=ls)

#calculate central wavelength values for lab data
def central_wavelength_weighted(filter, ref, dark, wv1, wv2):
    trans = calc_transmission(filter, ref, dark)
    index1 = np.abs(wv_AA.value - wv1).argmin()
    index2 = np.abs(wv_AA.value - wv2).argmin()
    transmissions = trans[index1:index2]
    wavelengths = wv_AA[index1:index2]
    wavelengths_arr = np.array(wavelengths)
    transmissions_arr = np.array(transmissions)
    transmissions_normalized = transmissions_arr / np.sum(transmissions_arr)
    weighted_avg = np.sum(wavelengths_arr * transmissions_normalized)
    return weighted_avg

#calculate central wavelength value for chroma data
def central_wavelength_chroma(input, wv1, wv2):
    wavelengths, transmissions = calc_chroma(input)
    wavelengths_interp = np.linspace(wv1, wv2, num=1000)  # Increase num for finer resolution
    transmissions_interp = np.interp(wavelengths_interp, wavelengths.value, transmissions)
    transmissions_normalized = transmissions_interp / np.sum(transmissions_interp)
    weighted_avg = np.sum(wavelengths_interp * transmissions_normalized)
    return weighted_avg

#calculate central wavelength values for svo data (UVOT and SDSS)
def central_wavelength_svo(input, wv1, wv2):
    transmissions_u, wavelengths_u = calc_svo(input)
    transmissions, wavelengths = calc_svo(input)
    
    wavelengths_interp = np.linspace(wv1, wv2, num=1000)  # Increase num for finer resolution
    transmissions_interp = np.interp(wavelengths_interp, wavelengths, transmissions)
    
    transmissions_normalized = transmissions_interp / np.sum(transmissions_interp)
    
    weighted_avg = np.sum(wavelengths_interp * transmissions_normalized)
    return weighted_avg

#read in atmospheric data
def read_atmo_data(data):
    with open(data, 'r') as file:
        file.readline()
        file.readline()
        atmo = np.loadtxt(file, dtype=float)
    atmo[:, 1] = 10 ** (-0.4 * atmo[:, 1])
    wv_atmo = atmo[:, 0][:59]
    trans_atmo = atmo[:, 1][:59]
    return wv_atmo, trans_atmo


#plot atmospheric data
def plot_atmo(data, label, color, ls):
    wv_plt, trans_plt = read_atmo_data(data)
    plt.plot(wv_plt, trans_plt, label = label, color = color, linestyle = ls)

#read in qe data
def read_pixis_qe():
    pixis_wv=[300,320,340,350,370,400,410,420,450,500,550,600,650,700,750]*u.nm
    pixis_qe=[.6,.61,.60,.58,.54,.6,.62,.62,.64,.65,.65,.65,.65,.64,.62]
    pixis_wv_AA = pixis_wv.to(u.AA)
    return pixis_qe, pixis_wv_AA

#plot qe data
def plot_pixis_qe(pixis_wv_AA, pixis_qe):
    pixis_qe_plt = [pixis_qe[i]*100 for i in range(len(pixis_qe))]
    plt.plot(pixis_wv_AA, pixis_qe_plt)


#get spectral data for SN 1992a
def get_spectra_92a(input):
        transmissions_u, wavelengths_u = calc_svo('Swift.UVOT.U_trn.xml')
        spec_92A = np.loadtxt(input, skiprows=1)
        normresp = transmissions_u / np.max(transmissions_u)

        spec_92A_b = np.interp(wavelengths_u, spec_92A[:, 0], spec_92A[:, 1])

        spec_92A_suvot = spec_92A_b * normresp * 1e14
        # wv_92a = 
        return spec_92A_suvot

#combine spectral data for SN 1992a, pixis qe data, atmospheric data, and data for filter tested in the lab
def plot_interp_lab(filter, ref, dark, color, label, observation_site):
        pixis_qe, pixis_wv_AA = read_pixis_qe()
        wv_val = [wv_AA[i].value for i in range(len(wv_AA))]
        pixis_wv_val = [pixis_wv_AA[i].value for i in range(len(pixis_wv_AA))]
        trans_uvot = calc_transmission(filter, ref, dark)
        # transmissions_u, wavelengths_u = calc_svo(input)
        spec_92A = np.loadtxt('sn1992a-19920124.214-hst.flm', skiprows=1)
        normresp = trans_uvot / np.max(trans_uvot)
        normresp_interp = np.interp(wv_val, wv_val, normresp)
        spec_92A_b = np.interp(wv_val, spec_92A[:, 0], spec_92A[:, 1])
        pixis_interp = np.interp(wv_val, pixis_wv_val[:6], pixis_qe[:6])
        wv_atmo, trans_atmo = read_atmo_data(observation_site)
        apo_interp = np.interp(wv_val, wv_atmo, trans_atmo)
        product1 = (pixis_interp * apo_interp) * (spec_92A_b)*1e14*normresp_interp
        plt.plot(wv_AA[773:1543], product1[773:1543], color = color, label = label)
        plt.legend()

#combine spectral data for SN 1992a and data from svo dataset
def plot_interp_svo(input, color, label):
        wv_val = [wv_AA[i].value for i in range(len(wv_AA))]
        transmissions_u, wavelengths_u = calc_svo(input)
        spec_92A = np.loadtxt('sn1992a-19920124.214-hst.flm', skiprows=1)
        normresp_svo = transmissions_u / np.max(transmissions_u)
        normresp_svo_interp = np.interp(wv_val, wavelengths_u, normresp_svo)

        spec_92A_b = np.interp(wv_val, spec_92A[:, 0], spec_92A[:, 1])
        svo_interp = np.interp(wv_val, wavelengths_u, transmissions_u)
        product1 = (svo_interp) * (spec_92A_b)*1e14*normresp_svo_interp
        plt.plot(wv_AA[773:1543], product1[773:1543], color = color, label = label)
        plt.legend()

#combine spectral data for SN 1992a, pixis qe data, atmospheric data, and reference data for chroma filter
def plot_interp_chroma(input, color, label, observation_site):
        pixis_qe, pixis_wv_AA = read_pixis_qe()
        wv_val = [wv_AA[i].value for i in range(len(wv_AA))]
        pixis_wv_val = [pixis_wv_AA[i].value for i in range(len(pixis_wv_AA))]
        transmissions_u, wavelengths_u  = calc_chroma(input) 
        spec_92A = np.loadtxt('sn1992a-19920124.214-hst.flm', skiprows=1)
        normresp_svo = transmissions_u / np.max(transmissions_u)
        normresp_svo_interp = np.interp(wv_val, wavelengths_u, normresp_svo)
        spec_92A_b = np.interp(wv_val, spec_92A[:, 0], spec_92A[:, 1])
        pixis_interp = np.interp(wv_val, pixis_wv_val[:6], pixis_qe[:6])
        wv_atmo, trans_atmo = read_atmo_data(observation_site)
        atmo_interp = np.interp(wv_val, wv_atmo, trans_atmo)
        product = (pixis_interp * atmo_interp) * (spec_92A_b)*1e14*normresp_svo_interp
        plt.plot(wv_AA[773:1543], product[773:1543], color = color, label = label)
        plt.legend()

#combine spectral data for SN 1992a, pixis qe data, atmospheric data, and reference data for chroma filter
def plot_interp_svo(input, color, label, observation_site):
        pixis_qe, pixis_wv_AA = read_pixis_qe()
        wv_val = [wv_AA[i].value for i in range(len(wv_AA))]
        pixis_wv_val = [pixis_wv_AA[i].value for i in range(len(pixis_wv_AA))]
        transmissions_u, wavelengths_u = calc_svo(input)
        spec_92A = np.loadtxt('sn1992a-19920124.214-hst.flm', skiprows=1)
        normresp_svo = transmissions_u / np.max(transmissions_u)
        normresp_svo_interp = np.interp(wv_val, wavelengths_u, normresp_svo)

        spec_92A_b = np.interp(wv_val, spec_92A[:, 0], spec_92A[:, 1])
        pixis_interp = np.interp(wv_val, pixis_wv_val[:6], pixis_qe[:6])
        svo_interp = np.interp(wv_val, wavelengths_u, transmissions_u)
        wv_atmo, trans_atmo = read_atmo_data(observation_site)
        apo_interp = np.interp(wv_val, wv_atmo, trans_atmo)
        # flux_interp = np.interp(wv_val, wv_92a, spec_92a)
        product1 = (pixis_interp * apo_interp * svo_interp) * (spec_92A_b)*1e14*normresp_svo_interp

        plt.plot(wv_AA[773:1543], product1[773:1543], color = color, label = label)
        plt.legend()



def main():
    # Plot transmission curves for lab data
    plt.figure(figsize=(12, 8))
    plot_transmission(knight_filter, knight_ref, d_30s, 400, 700, 'Knight Filter', 'blue', '-')
    plot_transmission(v_filter, v_ref, d_30s, 400, 700, 'V Filter', 'green', '--')
    plot_transmission(b_filter, b_ref, d_30s, 400, 700, 'B Filter', 'red', '-.')
    plot_transmission(r_filter, r_ref, d_30s, 400, 700, 'R Filter', 'purple', ':')
    plt.xlabel('Wavelength (Å)')
    plt.ylabel('Transmission')
    plt.legend()
    plt.title('Transmission Curves for Lab Filters')
    plt.grid(True)
    plt.show()

    # Plot chroma curves
    plt.figure(figsize=(12, 8))
    plot_chroma_curves('B-Bessell.txt', 400, 700, 'B-Bessell', 'orange', '-')
    plot_chroma_curves('V-Bessell.txt', 400, 700, 'V-Bessell', 'cyan', '--')
    plot_chroma_curves('R-Sloan.txt', 400, 700, 'R-Sloan', 'magenta', '-.')
    plt.xlabel('Wavelength (Å)')
    plt.ylabel('Transmission')
    plt.legend()
    plt.title('Chroma Filter Reference Curves')
    plt.grid(True)
    plt.show()

    # Plot SVO data
    plt.figure(figsize=(12, 8))
    plot_svo('Swift.UVOT.U_trn.xml', 400, 700, 'black', 'SVO UVOT', '-')
    plt.xlabel('Wavelength (Å)')
    plt.ylabel('Transmission')
    plt.legend()
    plt.title('SVO UVOT Transmission Curve')
    plt.grid(True)
    plt.show()

    # Plot average transmission curve for two filters tested in the lab
    plt.figure(figsize=(12, 8))
    plot_avg_trans(knight_filter, knight_ref, d_30s, v_filter, v_ref, d_30s, 400, 700, 'Average Transmission', 'blue', '-')
    plt.xlabel('Wavelength (Å)')
    plt.ylabel('Average Transmission')
    plt.legend()
    plt.title('Average Transmission Curve for Filters')
    plt.grid(True)
    plt.show()

    # Plot atmospheric data
    plt.figure(figsize=(12, 8))
    plot_atmo('atmo_data.txt', 'Atmospheric Data', 'gray', '-')
    plt.xlabel('Wavelength (nm)')
    plt.ylabel('Transmission')
    plt.legend()
    plt.title('Atmospheric Transmission Data')
    plt.grid(True)
    plt.show()

    # Plot QE data
    plt.figure(figsize=(12, 8))
    pixis_qe, pixis_wv_AA = read_pixis_qe()
    plot_pixis_qe(pixis_wv_AA, pixis_qe)
    plt.xlabel('Wavelength (Å)')
    plt.ylabel('QE (%)')
    plt.title('Pixis QE Data')
    plt.grid(True)
    plt.show()

    # Plot interpolated lab data with spectral data for SN 1992a
    plt.figure(figsize=(12, 8))
    plot_interp_lab(knight_filter, knight_ref, d_30s, 'blue', 'Lab Data with SN 1992a', 'atmo_data.txt')
    plt.xlabel('Wavelength (Å)')
    plt.ylabel('Flux')
    plt.title('Interpolated Lab Data with SN 1992a')
    plt.grid(True)
    plt.show()

    # Plot interpolated SVO data with spectral data for SN 1992a
    plt.figure(figsize=(12, 8))
    plot_interp_svo('Swift.UVOT.U_trn.xml', 'green', 'SVO with SN 1992a')
    plt.xlabel('Wavelength (Å)')
    plt.ylabel('Flux')
    plt.title('Interpolated SVO Data with SN 1992a')
    plt.grid(True)
    plt.show()

    # Plot interpolated chroma data with spectral data for SN 1992a
    plt.figure(figsize=(12, 8))
    plot_interp_chroma('B-Bessell.txt', 'red', 'Chroma with SN 1992a', 'atmo_data.txt')
    plt.xlabel('Wavelength (Å)')
    plt.ylabel('Flux')
    plt.title('Interpolated Chroma Data with SN 1992a')
    plt.grid(True)
    plt.show()

    # Plot interpolated SVO data with spectral data for SN 1992a and atmospheric data
    plt.figure(figsize=(12, 8))
    plot_interp_svo('Swift.UVOT.U_trn.xml', 'purple', 'SVO with SN 1992a and Atmosphere', 'atmo_data.txt')
    plt.xlabel('Wavelength (Å)')
    plt.ylabel('Flux')
    plt.title('Interpolated SVO Data with SN 1992a and Atmospheric Data')
    plt.grid(True)
    plt.show()

if __name__ == '__main__':
    main()
