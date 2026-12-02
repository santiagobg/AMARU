##############################################
# Author: Felié Ávila
# Date: 2025
from __future__ import print_function
# SPARCL imports
from sparcl.client import SparclClient
import numpy as np
import astropy.units as u
import pandas as pd
from astropy.table import Table
import os 
from astropy.io import fits 

#This function make a fits file with the retrived DESI data
def make_spectrum_fits(filename, wave, flux, ivar, wave_sigma, header_meta):
    """
    Create a FITS file containing spectral data and metadata.

    Parameters
    ----------
    filename : str
        Path to output FITS file.
    wave : array-like
        Wavelength array (Angstroms).
    flux : array-like
        Flux array (1e-17 erg cm-2 s-1 AA-1).
    ivar : array-like
        Inverse variance of flux (1e+34 cm4 s2 AA2 erg-2).
    wave_sigma : array-like
        Line-spread function width in pixels.
    header_meta : dict
        Metadata to include in primary header.
        Expected keys:
          'SPARCL_ID', 'TARGETID', 'RA', 'DEC', 'REDSHIFT',
          'SPECTYPE', 'REDSHIFT_ERR', 'REDSHIFT_WARNING',
          'FLUX_G', 'FLUX_R', 'FLUX_Z',
          'MW_TRANSMISSION_G', 'MW_TRANSMISSION_R', 'MW_TRANSMISSION_Z'.
    """
    # Ensure output directory exists
    os.makedirs(os.path.dirname(filename), exist_ok=True)

    # Primary HDU with header metadata
    primary_hdu = fits.PrimaryHDU()
    for key, value in header_meta.items():
        primary_hdu.header[key] = value

    # Define binary table columns
    cols = [
        fits.Column(name='WAVELENGTH', format='D', unit='Angstrom', array=wave),
        fits.Column(name='FLUX',       format='E', unit='1e-17 erg cm-2 s-1 AA-1', array=flux),
        fits.Column(name='IVAR',       format='E', unit='1e+34 cm4 s2 AA2 erg-2', array=ivar),
        fits.Column(name='WAVE_SIGMA', format='E', unit='pixel', array=wave_sigma),
    ]
    table_hdu = fits.BinTableHDU.from_columns(cols, name='SPECTRUM')

    # Write to file
    hdulist = fits.HDUList([primary_hdu, table_hdu])
    hdulist.writeto(filename, overwrite=True)

#################################################################
#################################################################
#READ the data coordinates Ex.
coords = pd.read_csv("./catalogs/lyke_selected_redshift_snr_zwarning.csv")
#################################################################
radius = 1.8 / 3600.0  # ~1.8″
inc = ["data_release", "datasetgroup", "dateobs", "dateobs_center", "dec",
    "exptime", "extra_files", "file", "flux", "instrument", "ivar", "mask",
    "model", "ra", "redshift", "redshift_err", "redshift_warning", "site",
    "sparcl_id", "specid", "specprimary", "spectype", "survey", "targetid",
    "telescope", "updated", "wave_sigma", "wavelength", "wavemax", "wavemin"]
spectra = []
found_records = []
found_desi = []
kk=0 #Counter to break the loop 
break_kk=10 #loop break value
for i, row in coords.iterrows():
    name,ra, dec = row["SDSS"],row["RAJ2000"], row["DEJ2000"] #Use the names of your table
    # 3a. Build numeric range constraints for this position
    cons = {
        "ra":  [ra - radius, ra + radius],
        "dec": [dec - radius, dec + radius],
        
        'data_release': ['DESI-DR1']
    }
    out = ['sparcl_id', 'specid', 'ra', 'dec', 'redshift'] 
    found = client.find(
        outfields=out,
        constraints=cons,
        limit=1
    )  
    #Check for coordinates coincidence and object found
    if found.count == 0:
        found_desi.append([SDSS_name,False,0])
        print(f"No spectrum within {radius}° of ({ra}, {dec})")
        continue

    sparcl_id = found.ids[0]

    # 4. Retrieve the spectrum (flux + wavelength arrays)
    retrieved = client.retrieve(
        uuid_list=[sparcl_id],
        include= inc
    )  

    rec = retrieved.records[0]
    wave = rec["wavelength"]
    ivar = rec["ivar"]
    flux = rec["flux"]
    wave_sigma = rec["wave_sigma"]
    header_meta = {
          'SPARCL_ID':        rec['sparcl_id'],
          'TARGETID':         rec['targetid'],
          'RA':               rec['ra'],
          'DEC':              rec['dec'],
          'REDSHIFT':         rec['redshift'],
          'SPECTYPE':         rec['spectype'],
          'REDSHIFT_ERR':     rec['redshift_err'],
          'REDSHIFT_WARN':    rec['redshift_warning']}
    outname = f"../desi_spectra_example/spec-{name}.fits"
    make_spectrum_fits(outname, wave, flux, ivar, wave_sigma, header_meta)
    
    kk+=1
    if kk>=break_kk:
        break
    
