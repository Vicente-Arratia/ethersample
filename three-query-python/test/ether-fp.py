'''
Get ETHER-FP sample from ETHER
'''
import numpy as np
import pandas as pd
from astropy.table import Table
from astropy.cosmology import Planck18 as cosmo

# Functions & Globals
def get_lum_edd(mbh):
	'''
	Calculates the Eddington Luminosity of a source given a Black Hole Mass in solar masses.
	Source: https://en.wikipedia.org/wiki/Eddington_luminosity
	Ref: Bariuan et al. 2022

	Parameters
	----------
	mbh: float or array
		Black hole mass in log(solar masses).
	Returns
	-------
		Eddington luminosity (L_EDD) in erg/s.
	'''
	return 1.26e38*(10**mbh)

def snu_to_nulnu(snu, ld, nu_obs):
	'''
	Converts observed flux (mJy) to specific rest-frame luminosity (erg/s)
	Note: To convert from erg/s/cm^2 to mJy follow: snu(cgs)/nu_obs/1e-26
	Reference: Eq. (8.22) in Scoville 2012, Gültekin et al. 2019, Ruffa et al. 2024.

	Parameters
	----------
	snu: float
		Observed flux in mJy.
	ld: float
		Luminosity distance in Mpc.
	nu_obs: float
		Observed frequency in Hz.

	Returns
	-------
		Specific rest-frame luminosity in erg/s.
	''' 
	return (snu*1e-26)*nu_obs*4*np.pi*(ld*3.086e24)**2

nodat = 9876543.
freqvec = [1, 2, 5, 8, 15, 23, 43, 86, 230, 345]
cm_freqvec = [5, 2, 1, 8, 15, 23] # Cm-wave frequencies from closest to 5 GHz to farthest
mm_freqvec = [230, 345, 86, 43, np.nan, np.nan] # As above but for mm-wave frequencies closest to 230 GHz to farthest

# Import main ETHER sample
ether = Table.read('/home/ether/ethersample/shared-files/ether-1p0.fits').to_pandas()

# Mask to keep only sources with black hole mass detections, redshift, and a positive X-ray flux detections:
ether = ether[(ether['MBH'] != nodat) & (ether['MBHLIM'] == 0)
			  & (ether['FLUXXRAY'] != nodat) & (ether['FLUXXRAY'] > 0) & (ether['FLUXXRAYLIM'] == 0)
			  & (ether['Z'] != nodat) & (ether['Z'] > 0)]

# Keep only sources with at least 1 positive radio-wave flux detection
mask1 = [(ether[f'FLUX{freq}'] != nodat) for freq in freqvec]
mask2 = [(ether[f'FLUX{freq}'] > 0) for freq in freqvec]
mask3 = [(ether[f'FLUX{freq}LIM'] == 0) for freq in freqvec]
ether = ether[(mask1[0] & mask2[0] & mask3[0])
                | (mask1[1] & mask2[1] & mask3[1])
                | (mask1[2] & mask2[2] & mask3[2])
                | (mask1[3] & mask2[3] & mask3[3])
                | (mask1[4] & mask2[4] & mask3[4])
                | (mask1[5] & mask2[5] & mask3[5])
                | (mask1[6] & mask2[6] & mask3[6])
                | (mask1[7] & mask2[7] & mask3[7])
                | (mask1[8] & mask2[8] & mask3[8])
                | (mask1[9] & mask2[9] & mask3[9])].reset_index()

# Removes repeated blank spaces from names
ether['ONAME'] = pd.Series([name.strip() for name in ether['ONAME']], dtype = 'str')
ether = ether.replace(nodat, np.nan)

# Calculate luminosity distance
ether['LUMDIST'] = cosmo.luminosity_distance(ether['Z']).value

# Calculate X-ray luminosities
ether['LUMX'] = snu_to_nulnu(ether['FLUXXRAY']/ether['FREQXRAY']/1e-26, ether['LUMDIST'], ether['FREQXRAY']) # Value
ether['LUMXHI'] = snu_to_nulnu(ether['FLUXXRAYHI']/ether['FREQXRAY']/1e-26, ether['LUMDIST'], ether['FREQXRAY']) # Upper limit
ether['LUMXLO'] = snu_to_nulnu(ether['FLUXXRAYLO']/ether['FREQXRAY']/1e-26, ether['LUMDIST'], ether['FREQXRAY']) # Lower limit

mask = ether['LUMXHI'].isna()
ether.loc[mask, 'LUMXHI'] = snu_to_nulnu((ether['FLUXXRAY'] + ether['FLUXXRAY']*0.1)/ether['FREQXRAY']/1e-26, ether['LUMDIST'], ether['FREQXRAY'])[mask] # Fake 10% error upper limit

mask = ether['LUMXLO'].isna()
ether.loc[mask, 'LUMXLO'] = snu_to_nulnu((ether['FLUXXRAY'] - ether['FLUXXRAY']*0.1)/ether['FREQXRAY']/1e-26, ether['LUMDIST'], ether['FREQXRAY'])[mask] # Fake 10% error lower limit

# Calculate OIII luminosities
mask = (ether['FLUXO3'] > 0)
ether['LUMO3'] = snu_to_nulnu(ether['FLUXO3']/5.98e14/1e-26, ether['LUMDIST'], 5.98e14)[mask]

mask = (ether['FLUXO3'] > 0) & (ether['FLUXO3ERR'] > 0) 
ether['LUMO3HI'] = snu_to_nulnu((ether['FLUXO3']/5.98e14/1e-26) + (ether['FLUXO3ERR']/5.98e14/1e-26), ether['LUMDIST'], 5.98e14)[mask]
ether['LUMO3LO'] = snu_to_nulnu((ether['FLUXO3']/5.98e14/1e-26) - (ether['FLUXO3ERR']/5.98e14/1e-26), ether['LUMDIST'], 5.98e14)[mask]

mask = (ether['FLUXO3'] > 0) & (ether['FLUXO3ERR'].isna() | (ether['FLUXO3ERR'] == 0))
ether.loc[mask, 'LUMO3HI'] = snu_to_nulnu((ether['FLUXO3']/5.98e14/1e-26) + (ether['FLUXO3']/5.98e14/1e-26)*0.1, ether['LUMDIST'], 5.98e14)[mask] # Fake 10% error upper limit
ether.loc[mask, 'LUMO3LO'] = snu_to_nulnu((ether['FLUXO3']/5.98e14/1e-26) - (ether['FLUXO3']/5.98e14/1e-26)*0.1, ether['LUMDIST'], 5.98e14)[mask] # Fake 10% error lower limit

# Calculate radio luminosities
for freq in freqvec:
	mask = (ether[f'FLUX{freq}'] > 0)
	ether[f'LUM{freq}'] = snu_to_nulnu(ether[f'FLUX{freq}'], ether['LUMDIST'], freq*1e9)[mask] # Value

	mask = (ether[f'FLUX{freq}'] > 0) & (ether[f'FLUX{freq}ERR'] > 0) 
	ether[f'LUM{freq}HI'] = snu_to_nulnu(ether[f'FLUX{freq}'] + ether[f'FLUX{freq}ERR'], ether['LUMDIST'], freq*1e9)[mask] # Upper limit
	ether[f'LUM{freq}LO'] = snu_to_nulnu(ether[f'FLUX{freq}'] - ether[f'FLUX{freq}ERR'], ether['LUMDIST'], freq*1e9)[mask] # Lower limit

	mask = (ether[f'FLUX{freq}'] > 0) & (ether[f'FLUX{freq}ERR'].isna() | (ether[f'FLUX{freq}ERR'] == 0))
	ether.loc[mask, f'LUM{freq}HI'] = snu_to_nulnu(ether[f'FLUX{freq}'] + ether[f'FLUX{freq}']*0.1, ether['LUMDIST'], freq*1e9)[mask] # Fake 10% error upper limit
	ether.loc[mask, f'LUM{freq}LO'] = snu_to_nulnu(ether[f'FLUX{freq}'] - ether[f'FLUX{freq}']*0.1, ether['LUMDIST'], freq*1e9)[mask] # Fake 10% error lower limit
	
	ether[f'R{freq}'] = np.log10(ether[f'LUM{freq}']/ether['LUMX']) # Radio loudness

# Bin fluxes together
ether['FLUXCM'], ether['FLUXMM'] = np.nan, np.nan # Creates columns to bin cm and mm-wave fluxes together

for cm_freq, mm_freq in zip(cm_freqvec, mm_freqvec):
    # Bin cm-wave fluxes
    mask = ether['FLUXCM'].isna() & ether[f'FLUX{cm_freq}'].notna() & (ether[f'FLUX{cm_freq}'] > 0) & (ether[f'FLUX{cm_freq}LIM'] == 0)
    ether.loc[mask, 'FLUXCM'] = ether[f'FLUX{cm_freq}'][mask] # Cm-wave flux detection closest to 5 GHz
    ether.loc[mask, 'FLUXCMERR'] = ether[f'FLUX{cm_freq}ERR'][mask] # Error in FLUXCM
    ether.loc[mask, 'FREQCM'] = cm_freq # Frequency of FLUXCM
    ether.loc[mask, 'RESCM'] = ether[f'RES{cm_freq}'][mask] # Resolution of FLUXMM

    # Bin mm-wave fluxes
    if np.isnan(mm_freq) == False:
        mask = ether['FLUXMM'].isna() & ether[f'FLUX{mm_freq}'].notna() & (ether[f'FLUX{mm_freq}'] > 0) & (ether[f'FLUX{mm_freq}LIM'] == 0)
        ether.loc[mask, 'FLUXMM'] = ether[f'FLUX{mm_freq}'][mask] # Mm-wave flux detection closest to 230 GHz
        ether.loc[mask, 'FLUXMMERR'] = ether[f'FLUX{mm_freq}ERR'][mask] # Error in FLUXMM
        ether.loc[mask, 'FREQMM'] = mm_freq # Frequency of FLUXMM
        ether.loc[mask, 'RESMM'] = ether[f'RES{mm_freq}'][mask] # Resolution of FLUXMM

for freq in ['CM', 'MM']:
	mask = (ether[f'FLUX{freq}'] > 0)
	ether[f'LUM{freq}'] = snu_to_nulnu(ether[f'FLUX{freq}'], ether['LUMDIST'], ether[f'FREQ{freq}']*1e9)[mask] # Value

	mask = (ether[f'FLUX{freq}'] > 0) & (ether[f'FLUX{freq}ERR'] > 0) 
	ether[f'LUM{freq}HI'] = snu_to_nulnu(ether[f'FLUX{freq}'] + ether[f'FLUX{freq}ERR'], ether['LUMDIST'], ether[f'FREQ{freq}']*1e9)[mask] # Upper limit
	ether[f'LUM{freq}LO'] = snu_to_nulnu(ether[f'FLUX{freq}'] - ether[f'FLUX{freq}ERR'], ether['LUMDIST'], ether[f'FREQ{freq}']*1e9)[mask] # Lower limit

	mask = (ether[f'FLUX{freq}'] > 0) & (ether[f'FLUX{freq}ERR'].isna() | (ether[f'FLUX{freq}ERR'] == 0))
	ether.loc[mask, f'LUM{freq}HI'] = snu_to_nulnu(ether[f'FLUX{freq}'] + ether[f'FLUX{freq}']*0.1, ether['LUMDIST'], ether[f'FREQ{freq}']*1e9)[mask] # Fake 10% error upper limit
	ether.loc[mask, f'LUM{freq}LO'] = snu_to_nulnu(ether[f'FLUX{freq}'] - ether[f'FLUX{freq}']*0.1, ether['LUMDIST'], ether[f'FREQ{freq}']*1e9)[mask] # Fake 10% error lower limit

# Calculate radio spectral slope
mask = ether['FLUXMM'].notna() & ether['FLUXCM'].notna()
ether.loc[mask, 'ALPHA'] = (np.log10(ether['FLUXMM']/ether['FLUXCM'])/np.log10(ether['FREQMM']/ether['FREQCM']))[mask]
	
# Eddington ratio proxy
ether['LOGXlEDD'] = np.log10((ether['LUMX'])/get_lum_edd(ether['MBH'].astype('float64')))
ether['LOGO3lEDD'] = np.log10((ether['LUMO3'])/get_lum_edd(ether['MBH'].astype('float64')))

# Save ETHER-FP sample
ether.to_csv('/home/ether/ethersample/shared-files/ether-fp.csv', index = False)