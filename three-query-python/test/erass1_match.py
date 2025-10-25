'''
Crossmatch between ETHER sample and eRASS1 main catalogue.
'''
import astropy.units as u
from astropy.table import Table
from astropy.coordinates import SkyCoord

nodat = 9876543.

ether = Table.read('/home/ether/ethersample/shared-files/ether-1p0.fits').to_pandas()
coord_mask = (ether['RA'] != nodat) & (ether['DEC'] != nodat) # Discard objects without coordinates
ether_coords = SkyCoord(ra = ether['RA'][coord_mask], dec = ether['DEC'][coord_mask], unit = 'deg')

erass1_main = Table.read('/home/ether/ethersample/three-query-python/in/eRASS1_Main.v1.1.fits').to_pandas()
erass1_main_coords = SkyCoord(ra = erass1_main['RA'], dec = erass1_main['DEC'], unit = 'deg')

# Crossmatch ETHER-FP to ADAF SED fit results
idx, d2d, d3d = ether_coords.match_to_catalog_sky(erass1_main_coords)
match_mask = d2d < 3*u.arcsec
ether = ether[coord_mask][match_mask]
erass1_main = erass1_main.iloc[idx[match_mask]].set_index(ether.index)

# Save matched ETHER and eRASS1 main to fits
ether = Table.from_pandas(ether)
ether.write('/home/ether/ethersample/shared-files/ether-match-to-erass1main.fits', format = 'fits', overwrite = True)

erass1_main = Table.from_pandas(erass1_main)
erass1_main.write('/home/ether/ethersample/shared-files/erass1main-match-to-ether.fits', format = 'fits', overwrite = True)