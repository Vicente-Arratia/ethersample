'''
Calculates radio spectral slope as the log of the ratio between mm and cm-wave fluxes.
'''
import numpy as np
from astropy.table import Table

# Globals
nodat = 9876543.
cm_freqvec = [5, 2, 1, 8, 15, 23] # Cm-wave frequencies from closest to 5 GHz to farthest
mm_freqvec = [230, 345, 86, 43, nodat, nodat] # As above but for mm-wave frequencies closest to 230 GHz to farthest

# Read data
ether = Table.read('/home/ether/ethersample/shared-files/ether-1p0.fits').to_pandas()
ether['FLUXCM'], ether['FLUXMM'] = nodat, nodat # Creates columns to bin cm and mm-wave fluxes together

# Bin fluxes together
for cm_freq, mm_freq in zip(cm_freqvec, mm_freqvec):
    # Bin cm-wave fluxes
    mask = (ether['FLUXCM'] == nodat) & (ether[f'FLUX{cm_freq}'] != nodat) & (ether[f'FLUX{cm_freq}'] > 0) & (ether[f'FLUX{cm_freq}LIM'] == 0)
    ether.loc[mask, 'FLUXCM'] = ether[f'FLUX{cm_freq}'][mask] # Cm-wave flux detection closest to 5 GHz
    ether.loc[mask, 'FLUXCMERR'] = ether[f'FLUX{cm_freq}ERR'][mask] # Error in FLUXCM
    ether.loc[mask, 'FREQCM'] = cm_freq # Frequency of FLUXCM
    ether.loc[mask, 'RESCM'] = ether[f'RES{cm_freq}'][mask] # Resolution of FLUXMM

    # Bin mm-wave fluxes
    if mm_freq != nodat:
        mask = (ether['FLUXMM'] == nodat) & (ether[f'FLUX{mm_freq}'] != nodat) & (ether[f'FLUX{mm_freq}'] > 0) & (ether[f'FLUX{mm_freq}LIM'] == 0)
        ether.loc[mask, 'FLUXMM'] = ether[f'FLUX{mm_freq}'][mask] # Mm-wave flux detection closest to 230 GHz
        ether.loc[mask, 'FLUXMMERR'] = ether[f'FLUX{mm_freq}ERR'][mask] # Error in FLUXMM
        ether.loc[mask, 'FREQMM'] = mm_freq # Frequency of FLUXMM
        ether.loc[mask, 'RESMM'] = ether[f'RES{mm_freq}'][mask] # Resolution of FLUXMM

# Calculate radio spectral slope
mask = (ether['FLUXMM'] != nodat) & (ether['FLUXCM'] != nodat)
ether.loc[mask, 'ALPHA'] = (np.log10(ether['FLUXMM']/ether['FLUXCM'])/np.log10(ether['FREQMM']/ether['FREQCM']))[mask]

# Save output
ether = ether.fillna(nodat)
ether = Table.from_pandas(ether)
ether.write('/home/ether/ethersample/shared-files/ether-1p0-alpha.fits', format = 'fits', overwrite = True)