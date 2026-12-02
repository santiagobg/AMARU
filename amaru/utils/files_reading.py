from __future__ import print_function

from astropy.io import fits 
import numpy as np
from astropy.table import Table
import os
import sys
from amaru.utils import ppxf_util_al_lab_wv as util
from sfdmap2 import sfdmap
import extinction
#INPUT 
######### Required parameters  ##########
#     file_dir: Directory of the .fits archive.
######### Optional parameters  ##########
#     lwl and upl: are the lower and upper limits for the observed wavelentgh that is going to be used to
#                  produce the spectrum fit. Default values are lwl=3800 and upl=10400
#     zz: Optional redshift value. It is used only when is provided and replace the redshift from the .fits
#         archive. Useful when the redshift is incorrect in the .fits archive

############################Read the SDSS fits file ###################################
def sdss_reading(self, file_dir,ivar_lim=0.005,lwl=3600,upl=11000,zz=None,my_sdfmaps=None):
    '''   -ivar_lim: limit value of the inverse variance from SDSS archive to make a mask. Values close to zero
               are pixels with large error. Default value is ivar_lim=0.005
    '''
    #     file_dir: Directory of the .fits archive. Must be an SDSS type .fits
    #self.file_dir=file_dir
    #print('READING FILE')
    hdu = fits.open(file_dir)
    hm=hdu[0].header
    ra_deg = hdu[0].header['plug_ra']     # RA 
    dec_deg = hdu[0].header['plug_dec']   #Dec
    #self.units=hdu[1].header['TUNIT1'] #For SDSS-V pipeline v6.1.3
    t = hdu[1].data

    h2=hdu[2].data
    self.z =h2['Z'][0]   # SDSS redshift estimate
    self.mjd=h2['MJD'][0] #SDSS MJD epoch
    #plateid=hdu[0].header['plateid'] # as new spectra don't have plateid just comment
    #if self.z>3:  #Change later for but redshift in the SDSS
     #   self.z=zz
    if zz is not None:
        self.z=zz
        print(f'WARNING: redshift set by zz option')
    if self.z<0:
        if zz is not None:
            print(f'WARNING: negative redshift {self.z} set by zz option')
        else:
            print(f'WARNING: negative redshift {self.z}\n use the zz option to set a different redshift')
        
    #For new templates uses a range (observed) where the SDSS data is not very noisy SB
    # in the observed wavelength we are going to use lwl=3800 and upl=10400. This means 
    # only a cut in the left part of the wavelength that is usually the one with less
    # realible pixels. The right wavelength extreme is usually masked later by the 'ivar' mask

    #Check for wavelengt small than 1200A

    if lwl/(1+self.z)<1200:
        lwl=1200*(1+self.z)
    

    mask = (t['loglam'] >= np.log10(lwl)) & (t['loglam'] <= np.log10(upl))
    loglam_gal = t['loglam'][mask]
    lam_gal = 10**loglam_gal
    lam_gal = np.array(lam_gal, dtype=np.float64)
    flux = t['flux'][mask]      
    #Use the ivar for noise
    self.ivar=t['ivar'][mask]
    self.wdisp = t['wdisp'][mask]        # Intrinsic dispersion of every pixel, in pixels units


    #Dereddening
    if my_sdfmaps is not None:
        map_dr = sfdmap.SFDMap(my_sdfmaps)
        ebv = map_dr.ebv(ra_deg, dec_deg)
        # Extinction curve
        A_lambda = extinction.fitzpatrick99(lam_gal, 3.1 * ebv) #Rv=3.1 typical Milky Way value

        # Deredden flux
        corr_dered = 10 ** (0.4 * A_lambda)
        flux_dered = flux * corr_dered
    else:
        flux_dered=flux
    
    self.scale_factor =  np.median(flux_dered)

    self.galaxy = flux/np.median(flux_dered)   # Normalize spectrum to avoid numerical issues

    ######MASK using the ivar
    
    self.iv_mask=(self.ivar>ivar_lim)  #Use ivar>0.0 in all the cases if not using a higher value

    #Replace the zero values in ivar by the median just to avoid inf values
    #These values are going to be masked in the fit process
    mivar=np.mean(self.ivar[self.ivar>0])
    self.ivar[self.ivar==0]=mivar
    self.ivar = np.nan_to_num(self.ivar, nan=mivar)
    if my_sdfmaps is not None:
        self.noise=np.sqrt(corr_dered**2/self.ivar)
        self.noise=self.noise/self.scale_factor
    else:
        self.noise=np.sqrt(1/self.ivar)
        self.noise=self.noise/self.scale_factor
    # noise = galaxy*0 + mivar#0.0166       # Assume constant noise per pixel here if not having 'ivar' or equivalent

    ####add the Balmer continuum not well constrained range in templates in the mask
    #Balmer Continuum 3650 region to mask
    bcll=3610*(1+self.z) #in observed wavelength
    bcul=3690*(1+self.z) #in observed wavelength
    mask_bc = (lam_gal< bcll) | (lam_gal > bcul)
    for pm in range(len(self.iv_mask)):
        if mask_bc[pm]==False:
            self.iv_mask[pm]=False


    self.c = 299792.458                  # speed of light in km/s
    frac = lam_gal[1]/lam_gal[0]    # Constant lambda fraction per pixel
    self.velscale = np.log(frac)*self.c       # Constant velocity scale in km/s per pixel
    #print(f'My velscale {self.velscale}')
    dlam_gal = (frac - 1)*lam_gal   # Size of every pixel in Angstrom

    fwhm_gal = 2.355*self.wdisp*dlam_gal # Resolution FWHM of every pixel, in Angstroms


    # If the galaxy is at a significant redshift (z > 0.03), one would need to apply
    # a large velocity shift in PPXF to match the template to the galaxy spectrum.
    # This would require a large initial value for the velocity (V > 1e4 km/s)
    # in the input parameter START = [V,sig]. This can cause PPXF to stop!
    # The solution consists of bringing the galaxy spectrum roughly to the
    # rest-frame wavelength, before calling PPXF. In practice there is no
    # need to modify the spectrum in any way, given that a red shift
    # corresponds to a linear shift of the log-rebinned spectrum.
    # One just needs to compute the wavelength range in the rest-frame
    # and adjust the instrumental resolution of the galaxy observations.
    # This is done with the following three commented lines:
    #
    #Condition for high redshift # using always for further analysis and functions
    #if self.z>=0.0:
    self.lam_gal = lam_gal/(1+self.z)  # Compute approximate restframe wavelength
    self.fwhm_gals = fwhm_gal/(1+self.z)   # Adjust resolution in Angstrom
    self.scale_factor = self.scale_factor*(1+self.z) #Correct density flux 
    zck=0
    #############################Mask the extrem high values, posible bad pixels with good SN #########
    #Find if pixels at the blue end of the spectrum have high values
    #We want to mask these pixels 
    for indx_flx in range(len(self.galaxy)):
        if self.galaxy[indx_flx]>1e3:
            self.iv_mask[indx_flx]=False
    

############################Read the DESI fits file with the format from the extra_utils ###################################
def desi_reading(self, file_dir,ivar_lim=0.005,lwl=200,upl=11000,zz=None,my_sdfmaps=None):
    '''   -ivar_lim: limit value of the inverse variance from SDSS archive to make a mask. Values close to zero
               are pixels with large error. Default value is ivar_lim=0.005
    '''
    #     file_dir: Directory of the .fits archive. Must be an DESI type .fits with the auxiliar function download structure
    #self.file_dir=file_dir
    
    hdu = fits.open(file_dir)
    hm=hdu[0].header
    ra_deg = hdu[0].header['RA']     # RA 
    dec_deg = hdu[0].header['DEC']   #Dec
    self.z =hm['REDSHIFT']#[0]   # redshift estimate
    
    
    t = hdu[1].data
     #   self.z=zz
    if zz is not None:
        #print(zz)
        self.z=zz
        print(f'WARNING: redshift set by zz option')
    if self.z<0:
        if zz is not None:
            print(f'WARNING: negative redshift {self.z} set by zz option')
        else:
            print(f'WARNING: negative redshift {self.z}\n use the zz option to set a different redshift')
        

    #Check for wavelengt small than 1200A

    if lwl/(1+self.z)<1200:
        lwl=1200*(1+self.z)
    
    #print(lwl,upl)
    mask_d = (t['WAVELENGTH'] >= lwl) & (t['WAVELENGTH'] <= upl)
    desi_lam_gal = t['WAVELENGTH'][mask_d]
    #print(desi_lam_gal)
    desi_lam_gal = np.array(desi_lam_gal, dtype=np.float64)
    flux = t['FLUX'][mask_d]      
    #Use the ivar for noise
    desi_ivar=t['IVAR'][mask_d]
    desi_ivar=np.array(desi_ivar)
    self.wdisp = t['WAVE_SIGMA'][mask_d]        # Intrinsic dispersion of every pixel, in pixels units
    
    #Dereddening
    if my_sdfmaps is not None:
        
        map_dr = sfdmap.SFDMap(my_sdfmaps)
        ebv = map_dr.ebv(ra_deg, dec_deg)
        # Extinction curve
        A_lambda = extinction.fitzpatrick99(desi_lam_gal, 3.1 * ebv) #Rv=3.1 typical Milky Way value

        # Deredden flux
        corr_dered = 10 ** (0.4 * A_lambda)
        flux_dered = flux * corr_dered
        #For ivar
        var_dered = np.full_like(desi_ivar, 1e30, dtype=float)
        goodv = desi_ivar > 0
        var_dered[goodv] = corr_dered[goodv]**2 / desi_ivar[goodv]

       # var_dered=(corr_dered**2/desi_ivar)
        ivar_dered=1/var_dered
        
    else:
        flux_dered=flux
        ivar_dered=desi_ivar

    #print('Compleate Dereddening')
    
    #Use Log_Rebin to rebin the spectrum
    specNew, logLam, velscale = util.log_rebin([desi_lam_gal[0],desi_lam_gal[-1]],flux_dered)
    velscale=velscale[0]
    #print(velscale)
    
    self.scale_factor =  np.median(specNew)

    self.galaxy = specNew/np.median(flux_dered)   # Normalize spectrum to avoid numerical issues

    ###### MASK using the ivar #########

    ##Rebin the var
    var = np.where((ivar_dered > 0) & np.isfinite(ivar_dered), 1.0 / ivar_dered, np.nan)
    
    lam_gal = np.exp(logLam)
    wave=desi_lam_gal
    # Now compute rebinned variance consistent with linear interpolation weights:
    # We'll compute for each new_wave(logLam) pixel the two original pixels that bracket it and weights.
    # This is equivalent to linear interpolation; more general kernels can be used analogously.
    idx = np.searchsorted(wave, lam_gal)  # index of first original pixel >= new_wave
    idx = np.clip(idx, 1, len(wave)-1)
    
    x0 = wave[idx-1]
    x1 = wave[idx]
    w1 = (lam_gal - x0) / (x1 - x0)       # weight for idx (right)
    w0 = 1.0 - w1                          # weight for idx-1 (left)
    
    var_left = var[idx-1]
    var_right = var[idx]
    
    rebinned_var = (w0**2) * var_left + (w1**2) * var_right

    self.ivar=1/rebinned_var  #This is the new rebinned ivar
    
    self.iv_mask=(self.ivar>ivar_lim)  #Use ivar>0.0 in all the cases if not using a higher value

    #Replace the zero values in ivar by the median just to avoid inf values
    #These values are going to be masked in the fit process
    mivar=np.mean(self.ivar[self.ivar>0])
    self.ivar[self.ivar==0]=mivar
    self.ivar = np.nan_to_num(self.ivar, nan=mivar)
    self.noise=np.sqrt(1/self.ivar)
    self.noise=self.noise/self.scale_factor
    # noise = galaxy*0 + mivar#0.0166       # Assume constant noise per pixel here if not having 'ivar' or equivalent

    ####add the Balmer continuum not well constrained range in templates in the mask
    #Balmer Continuum 3650 region to mask
    bcll=3610*(1+self.z) #in observed wavelength
    bcul=3690*(1+self.z) #in observed wavelength
    mask_bc = (lam_gal< bcll) | (lam_gal > bcul)
    for pm in range(len(self.iv_mask)):
        if mask_bc[pm]==False:
            self.iv_mask[pm]=False


    self.c = 299792.458                  # speed of light in km/s
    frac = lam_gal[1]/lam_gal[0]    # Constant lambda fraction per pixel
    self.velscale = velscale       # Constant velocity scale in km/s per pixel

    dlam_gal = (frac - 1)*lam_gal  # Size of every pixel in Angstrom

    fwhm_gal = 2.355*self.wdisp*dlam_gal # Resolution FWHM of every pixel, in Angstroms


    # If the galaxy is at a significant redshift (z > 0.03), one would need to apply
    # a large velocity shift in PPXF to match the template to the galaxy spectrum.
    # This would require a large initial value for the velocity (V > 1e4 km/s)
    # in the input parameter START = [V,sig]. This can cause PPXF to stop!
    # The solution consists of bringing the galaxy spectrum roughly to the
    # rest-frame wavelength, before calling PPXF. In practice there is no
    # need to modify the spectrum in any way, given that a red shift
    # corresponds to a linear shift of the log-rebinned spectrum.
    # One just needs to compute the wavelength range in the rest-frame
    # and adjust the instrumental resolution of the galaxy observations.
    # This is done with the following three commented lines:
    #
    #Condition for high redshift # using always for further analysis and functions
    if self.z>=0.0:
        self.lam_gal = lam_gal/(1+self.z)  # Compute approximate restframe wavelength
        self.fwhm_gals = fwhm_gal/(1+self.z)   # Adjust resolution in Angstrom
        self.scale_factor = self.scale_factor*(1+self.z) #Correct density flux 
        zck=0
    else:
        zck=1

    #############################Mask the extrem high values, posible bad pixels with good SN #########
    #Find if pixels at the blue end of the spectrum have high values
    #We want to mask these pixels 
    for indx_flx in range(len(self.galaxy)):
        if self.galaxy[indx_flx]>1e3:
            self.iv_mask[indx_flx]=False