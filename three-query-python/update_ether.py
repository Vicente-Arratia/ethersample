'''
Updates the ETHER sample with new data from astroqueries to the SDSS, SIMBAD, and NED databases, and also from the CSC, FIRST and VLASS catalogues.
'''
import numpy as np
import pandas as pd
from astropy import units as u
from astropy.table import Table
from astropy.coordinates import SkyCoord
from astropy.cosmology import WMAP9 as cosmo

# Functions & Globals
def nulnu_to_snu(nulnu, ld, nu_obs):
	'''
	Converts rest-frame luminosity (erg/s) to observed flux (mJy)
	Reference: Eq. (8.22) in Scoville 2012

	Parameters
	----------
	nulnu: float
		Rest-frame luminosity in erg/s. (i.e., Luminosity at (1+z)*nu_obs)
	ld: float
		Luminosity distance in Mpc.
	nu_obs: float
		Observed frequency in Hz.

	Returns
	-------
		Observed flux in mJy.
	''' 
	return nulnu/(1e-26*nu_obs*4*np.pi*(ld*3.086e24)**2)

# Read ETHER FITS file
nodat = 9876543
ether = Table.read('/home/ether/ethersample/shared-files/two-sample-idl-master-nonotes.fits').to_pandas()
ether['ALTNAME'] = pd.Series([name.strip() for name in ether['ALTNAME']], dtype = 'str') # Removes repeated blank spaces from entries
coord_mask = (ether['RA'] != nodat) & (ether['DEC'] != nodat) # Discard objects without coordinates
ether_coords = SkyCoord(ra = ether['RA'][coord_mask], dec = ether['DEC'][coord_mask], unit = 'deg')

# Create DataFrame to keep track of the number of objects with data in updated columns before and after the update
comparison = pd.DataFrame({
    'COLNAME': ['ETHER', 'ALTNAME', 'Z', 'DIST', 'AGNTYPE', 'T'] + [f'FLUX{freq}' for freq in [1, 2, 5, 8, 15, 23, 43, 86, 230, 345, 'XRAY', 'O3']],
    'TOTALORG': [len(ether), len(ether[ether['ALTNAME'] != '']), len(ether[ether['Z'] != nodat]),  len(ether[ether['DIST'] != nodat]), len(ether[ether['AGNTYPE'] != nodat]), len(ether[ether['T'] != nodat])] + [len(ether[ether[f'FLUX{freq}'] != nodat]) for freq in [1, 2, 5, 8, 15, 23, 43, 86, 230, 345, 'XRAY']] + [0]
})

# Define T-value convention to follow for galaxy morphological type
morph_types = {
    'E': -5, 'E-S0': -4, 'E/S0': -4, 'L-': -3, 'S0-': -3,
    'L': -2, 'S0': -2, 'L+': -1, 'S0+': -1, 'S0/a': 0,
    'S0-a': 0, 'Sa': 1, 'Sab': 2, 'Sb': 3, 'Sbc': 4,
    'Sc': 5, 'Scd': 6, 'Sd': 7, 'Sdm': 8, 'pec': 15
    }

# Define numeric codes for specific AGN types
agn_types = {
    'Seyfert': 2, 'Seyfert_1': 1, 'Seyfert_2': 2, 'BLLac': 3, 'BLLac_Candidate': 3, 'Blazar': 4, 'Blazar_Candidate': 4,
    'LINER': 5, 'QSO': 6, 'QSO_Candidate': 6, 'RadioG': 7, 'RadioS': 7, 'AGN': 8, 'AGN_Candidate': 8, 'G': 12, 'GALAXY': 12, 'HII_G': 20
}

# Specify catalogues path and coordinate columns
catalogues = {
    'ned': ['/home/ether/ethersample/three-query-python/out/ether_ned_query.csv', 'RA', 'DEC', 10, 610],
    'simbad': ['/home/ether/ethersample/three-query-python/out/ether_simbad_query.csv', 'RA_d', 'DEC_d', 10, 611],
    'sdss': ['/home/ether/ethersample/three-query-python/out/ether_sdss_query.csv', 'ra', 'dec', 10, 612],
    'csc': ['/home/ether/ethersample/three-query-python/in/csc.csv', 'ra', 'dec', 10, 613],
    'first': ['/home/ether/ethersample/three-query-python/in/first.csv', 'RA', 'DEC', 10, 614],
    'vlass': ['/home/ether/ethersample/three-query-python/in/vlass.csv', 'RAdeg', 'DEdeg', 10, 615],
    'ned_1': ['/home/ether/ethersample/three-query-python/out/ether_ned_phot_1.4.csv', 'RA', 'DEC', 10, 610],
    'ned_2': ['/home/ether/ethersample/three-query-python/out/ether_ned_phot_2.2.csv', 'RA', 'DEC', 10, 610],
    'ned_5': ['/home/ether/ethersample/three-query-python/out/ether_ned_phot_4.8.csv', 'RA', 'DEC', 10, 610],
    'ned_8': ['/home/ether/ethersample/three-query-python/out/ether_ned_phot_8.6.csv', 'RA', 'DEC', 10, 610],
    'ned_15': ['/home/ether/ethersample/three-query-python/out/ether_ned_phot_15.csv', 'RA', 'DEC', 10, 610],
    'ned_23': ['/home/ether/ethersample/three-query-python/out/ether_ned_phot_23.csv', 'RA', 'DEC', 10, 610],
    'ned_43': ['/home/ether/ethersample/three-query-python/out/ether_ned_phot_43.csv', 'RA', 'DEC', 10, 610],
    'ned_86': ['/home/ether/ethersample/three-query-python/out/ether_ned_phot_86.csv', 'RA', 'DEC', 10, 610],
    'ned_230': ['/home/ether/ethersample/three-query-python/out/ether_ned_phot_230.csv', 'RA', 'DEC', 10, 610],
    'ned_345': ['/home/ether/ethersample/three-query-python/out/ether_ned_phot_345.csv', 'RA', 'DEC', 10, 610],
    'ned_xray': ['/home/ether/ethersample/three-query-python/out/ether_ned_phot_xray.csv', 'RA', 'DEC', 10, 610],
    'o3_ho+1997': ['/home/ether/ethersample/three-query-python/in/ho_1997_processed.csv', 'RA', 'DEC', 10, 'O3_FLUX', '', 1, 620],
    'o3_zaw+2019': ['/home/ether/ethersample/three-query-python/in/zaw_2019_processed.csv', 'RA', 'DEC', 10, 'O3_FLUX', 'O3_FLUXERR', 1, 621],
    'o3_jin+2023': ['/home/ether/ethersample/three-query-python/in/jin_2023_processed.csv', 'RA', 'DEC', 3, 'O3_FLUX', 'O3_FLUXERR', 1, 622],
    'o3_sdss+dr18': ['/home/ether/ethersample/three-query-python/in/sdss_dr18_o3.csv', 'ra', 'dec', 3, 'Flux_OIII_5006', 'Flux_OIII_5006_Err', 1, 623],
    'o3_rakshit+2017': ['/home/ether/ethersample/three-query-python/in/rakshit_2017.csv', 'RAJ2000', 'DEJ2000', 3, 'FO3', 'e_FO3', 1e-17, 624],
    'o3_shen+2011': ['/home/ether/ethersample/three-query-python/in/shen_2011.csv', 'RAJ2000', 'DEJ2000', 3, 'logLOIII5', 'e_logLOIII5', 'lum', 625],
    'o3_stern+2013': ['/home/ether/ethersample/three-query-python/in/stern_2013.csv', '_RA', '_DE', 3, 'logL_OIII_', '', 'lum', 626],
    'o3_saikia+2015': ['/home/ether/ethersample/three-query-python/in/saikia_2015.csv', 'RA', 'DEC', 10, 'Photometry Measurement', '', 1, 627],
    'o3_gonzalez_martin+2009': ['/home/ether/ethersample/three-query-python/in/gonzalez_martin_2009.csv', 'RAJ2000', 'DEJ2000', 10, 'FOIII', '', 1e-14, 628],
    'o3_moustakas+2010': ['/home/ether/ethersample/three-query-python/in/moustakas_2010.csv', 'RAJ2000', 'DEJ2000', 10, 'FOIII', 'e_FOIII', 1e-15, 629],
    'o3_brown+2017': ['/home/ether/ethersample/three-query-python/in/brown_2017.csv', '_RA', '_DE', 10, 'O3', 'e_O3', 1e-14, 630],
    'o3_gu+2006': ['/home/ether/ethersample/three-query-python/in/gu_2006.csv', '_RA', '_DE', 10, 'F_OIII_', 'e_F_OIII_', 1e-16, 631],
    'jet_velzen+2012': ['/home/ether/ethersample/three-query-python/in/velzen_2012.csv', 'RAdeg', 'DEdeg', 3, 650],
    'jet_liu+2002': ['/home/ether/ethersample/three-query-python/in/liu_2002.csv', 'RA', 'Dec', 3, 651]
}

for catalogue, features in catalogues.items():
    if catalogue[:3] == 'o3_':
        file, ra_col, dec_col, xmatch_radius, o3_flux_col, o3_flux_err_col, cf, source = features[0], features[1], features[2], features[3], features[4], features[5], features[6], features[7]
    else:
        file, ra_col, dec_col, xmatch_radius, source = features[0], features[1], features[2], features[3], features[4]
    
    # Read catalogue
    try:
        new_data = pd.read_csv(file, float_precision = 'round_trip')
        new_data = new_data[(new_data[ra_col] != '-') & (new_data[dec_col] != '-')]
    except FileNotFoundError:
        print(f'\nCatalogue not found: {file}')
        continue

    # Crossmatch
    new_data_coords = SkyCoord(ra = new_data[ra_col], dec = new_data[dec_col], unit = 'deg')
    idx, d2d, d3d = ether_coords.match_to_catalog_sky(new_data_coords)
    xmatch = d2d < xmatch_radius*u.arcsec
    ether_match = ether[coord_mask][xmatch]
    new_data_match = new_data.iloc[idx[xmatch]].set_index(ether_match.index)

    # Update ETHER
    if catalogue == 'sdss':
        ### Post-process catalogue ###
        # Remove "b''" from class column
        new_data_match.loc[ether_match.index, 'class'] = [j[2:-1] for j in new_data_match['class']]

        ### Update ETHER ###
        # Fill AGN type
        mask = (ether_match['AGNTYPE'] == nodat) & new_data_match['class'].isin(agn_types.keys())
        ether.loc[ether_match.index[mask], 'AGNTYPE'] = new_data_match['class'][mask].map(agn_types).astype(ether['AGNTYPE'].dtype)
        ether.loc[ether_match.index[mask], 'AGNTYPEPUB'] = pd.Series(np.repeat(source, len(ether_match[mask])), index = ether_match.index[mask], dtype = ether['AGNTYPEPUB'].dtype)
    
        # Fill redshift
        mask = (ether_match['Z'] == nodat) & new_data_match['z'].notna()
        ether.loc[ether_match.index[mask], 'Z'] = new_data_match['z'][mask].astype(ether['Z'].dtype)
        ether.loc[ether_match.index[mask], 'ZERR'] = new_data_match['zErr'][mask].astype(ether['ZERR'].dtype)
        ether.loc[ether_match.index[mask], 'ZPUB'] = pd.Series(np.repeat(source, len(ether_match[mask])), index = ether_match.index[mask], dtype = ether['ZPUB'].dtype)

    elif catalogue == 'simbad':
        ### Post-process catalogue ###
        # Parsec to Megaparsec
        mask = new_data_match['Distance_unit'] == 'pc'
        new_data_match.loc[ether_match.index[mask], 'Distance_distance'] = new_data_match['Distance_distance'][mask]*1e-6
        
        # Kiloparsec to Megaparsec
        mask = new_data_match['Distance_unit'] == 'kpc'
        new_data_match.loc[ether_match.index[mask], 'Distance_distance'] = new_data_match['Distance_distance'][mask]*1e-3

        # Replace suspicious morphological types with NaN
        mask = new_data_match['MORPH_TYPE'] == '?...'
        new_data_match.loc[mask, 'MORPH_TYPE'] = np.nan

        ### Update ETHER ###
        # Fill redshift
        mask = (ether_match['Z'] == nodat) & new_data_match['Z_VALUE_SIMBAD'].notna()
        ether.loc[ether_match.index[mask], 'Z'] = new_data_match['Z_VALUE_SIMBAD'][mask].astype(ether['Z'].dtype)
        ether.loc[ether_match.index[mask], 'ZPUB'] = pd.Series(np.repeat(source, len(ether_match[mask])), index = ether_match.index[mask], dtype = ether['ZPUB'].dtype)
        
        # Fill Distance
        mask = (ether_match['DIST'] == nodat) & (new_data_match['Distance_distance'] > 0) & new_data_match['Z_VALUE_SIMBAD'].notna()
        ether.loc[ether_match.index[mask], 'DIST'] = (new_data_match['Distance_distance'][mask]/((1 + new_data_match['Z_VALUE_SIMBAD'][mask])**2)).astype(ether['DIST'].dtype) # Converts SIMBAD luminosity distance to angular diameter distance
        ether.loc[ether_match.index[mask], 'DISTPUB'] = pd.Series(np.repeat(source, len(ether_match[mask])), index = ether_match.index[mask], dtype = ether['DISTPUB'].dtype)
        
        # Fill morphological type from Hubble classification
        mask = (ether_match['MORPHTYPE'] == nodat) & new_data_match['MORPH_TYPE'].notna() & pd.to_numeric(new_data_match['MORPH_TYPE'], errors = 'coerce').isna()
        ether.loc[ether_match.index[mask], 'MORPHTYPE'] = new_data_match['MORPH_TYPE'][mask].astype(ether['MORPHTYPE'].dtype)

        # Fill/Replace (non visual classification) T-value mapped from Hubble classification
        mask = (ether_match['TPUB'] != 511) & new_data_match['MORPH_TYPE'].isin(morph_types.keys())  # TPUB = 511: From 2MRS visual classification
        ether.loc[ether_match.index[mask], 'T'] = new_data_match['MORPH_TYPE'][mask].map(morph_types).astype(ether['T'].dtype)
        ether.loc[ether_match.index[mask], 'TPUB'] = pd.Series(np.repeat(source, len(ether_match[mask])), index = ether_match.index[mask], dtype = ether['TPUB'].dtype)

        # Fill/Replace (non visual classification) direct T-value
        mask = (ether_match['TPUB'] != 511) & pd.to_numeric(new_data_match['MORPH_TYPE'], errors = 'coerce').notna()
        ether.loc[ether_match.index[mask], 'T'] = new_data_match['MORPH_TYPE'][mask].astype(ether['T'].dtype)
        ether.loc[ether_match.index[mask], 'TPUB'] = pd.Series(np.repeat(source, len(ether_match[mask])), index = ether_match.index[mask], dtype = ether['TPUB'].dtype)

        # Fill AGN type
        mask = (ether_match['AGNTYPE'] == nodat) & new_data_match['OTYPE'].isin(agn_types.keys())
        ether.loc[ether_match.index[mask], 'AGNTYPE'] = new_data_match['OTYPE'][mask].map(agn_types).astype(ether['AGNTYPE'].dtype)
        ether.loc[ether_match.index[mask], 'AGNTYPEPUB'] = pd.Series(np.repeat(source, len(ether_match[mask])), index = ether_match.index[mask], dtype = ether['AGNTYPEPUB'].dtype)

    elif catalogue == 'ned':
        ### Update ETHER ###
        # Fill ALTNAME
        mask = (ether_match['ALTNAME'] == '') & new_data_match['Object Name'].notna()
        ether.loc[ether_match.index[mask], 'ALTNAME'] = new_data_match['Object Name'][mask].astype(ether['ALTNAME'].dtype)

        # Fill AGN type
        mask = (ether_match['AGNTYPE'] == nodat) & new_data_match['Type'].isin(agn_types.keys())
        ether.loc[ether_match.index[mask], 'AGNTYPE'] = new_data_match['Type'][mask].map(agn_types).astype(ether['AGNTYPE'].dtype)
        ether.loc[ether_match.index[mask], 'AGNTYPEPUB'] = pd.Series(np.repeat(source, len(ether_match[mask])), index = ether_match.index[mask], dtype = ether['AGNTYPEPUB'].dtype)

        # Fill redshift
        mask = (ether_match['Z'] == nodat) & new_data_match['Redshift'].notna()
        ether.loc[ether_match.index[mask], 'Z'] = new_data_match['Redshift'][mask].astype(ether['Z'].dtype)
        ether.loc[ether_match.index[mask], 'ZPUB'] = pd.Series(np.repeat(source, len(ether_match[mask])), index = ether_match.index[mask], dtype = ether['ZPUB'].dtype)
    
    elif catalogue == 'csc':
        ### Update ETHER ###
        # Fill/Update (lower resolution) X-ray fluxes (Extracted using the CSCView app. See: https://cdsarc.cds.unistra.fr/viz-bin/Cat?IX/57)
        mask = (((ether_match['FLUXXRAY'] != nodat) & (ether_match['RESXRAY'] > 1) & (new_data_match['flux_aper_h'] > 0))
                | ((ether_match['FLUXXRAY'] == nodat) & (new_data_match['flux_aper_h'] > 0)))
        ether.loc[ether_match.index[mask], 'FLUXXRAY'] = new_data_match['flux_aper_h'][mask].astype(ether['FLUXXRAY'].dtype)
        ether.loc[ether_match.index[mask], 'FLUXXRAYHI'] = new_data_match['flux_aper_hilim_h'][mask].astype(ether['FLUXXRAYHI'].dtype)
        ether.loc[ether_match.index[mask], 'FLUXXRAYLO'] = new_data_match['flux_aper_lolim_h'][mask].astype(ether['FLUXXRAYLO'].dtype)
        ether.loc[ether_match.index[mask], 'FREQXRAY'] = pd.Series(np.repeat(1.088e18, len(ether_match[mask])), index = ether_match.index[mask], dtype = ether['FREQXRAY'].dtype)
        ether.loc[ether_match.index[mask], 'RESXRAY'] = pd.Series(np.repeat(1, len(ether_match[mask])), index = ether_match.index[mask], dtype = ether['RESXRAY'].dtype)
        ether.loc[ether_match.index[mask], 'FLUXXRAYLIM'] = pd.Series(np.repeat(0, len(ether_match[mask])), index = ether_match.index[mask], dtype = ether['FLUXXRAYLIM'].dtype)
        ether.loc[ether_match.index[mask], 'PUBXRAY'] = pd.Series(np.repeat(source, len(ether_match[mask])), index = ether_match.index[mask], dtype = ether['PUBXRAY'].dtype)

    elif catalogue == 'first':
        ### Update ETHER ###
        # Fill/Update (lower resolution) 1 GHz fluxes (See: https://cdsarc.cds.unistra.fr/viz-bin/Cat?VIII/92)
        mask = (((ether_match['FLUX1'] != nodat) & (ether_match['RES1'] > 5) & (new_data_match['FINT'] > 0) & (new_data_match['SIDEPROB'] <= 0.05) & (new_data_match['SDSS_CLASS'] == 'g'))
                | ((ether_match['FLUX1'] == nodat) & (new_data_match['FINT'] > 0) & (new_data_match['SIDEPROB'] <= 0.05) & (new_data_match['SDSS_CLASS'] == 'g')))
        ether.loc[ether_match.index[mask], 'FLUX1'] = new_data_match['FINT'][mask].astype(ether['FLUX1'].dtype)
        ether.loc[ether_match.index[mask], 'RES1'] = pd.Series(np.repeat(5, len(ether_match[mask])), index = ether_match.index[mask], dtype = ether['RES1'].dtype)
        ether.loc[ether_match.index[mask], 'FLUX1LIM'] = pd.Series(np.repeat(0, len(ether_match[mask])), index = ether_match.index[mask], dtype = ether['FLUX1LIM'].dtype)
        ether.loc[ether_match.index[mask], 'SOURCE1'] = pd.Series(np.repeat(source, len(ether_match[mask])), index = ether_match.index[mask], dtype = ether['SOURCE1'].dtype)

    elif catalogue == 'vlass':
        ### Update ETHER ###
        # Fill/Update (lower resolution) 5 GHz fluxes (See: https://cdsarc.cds.unistra.fr/viz-bin/Cat?J/ApJS/255/30)
        mask = (((ether_match['FLUX5'] != nodat) & (ether_match['RES5'] > 2.5) & (new_data_match['Ftot'] > 0))
                | ((ether_match['FLUX5'] == nodat) & (new_data_match['Ftot'] > 0)))
        ether.loc[ether_match.index[mask], 'FLUX5'] = new_data_match['Ftot'][mask].astype(ether['FLUX5'].dtype)
        ether.loc[ether_match.index[mask], 'FLUX5ERR'] = new_data_match['e_Ftot'][mask].astype(ether['FLUX5ERR'].dtype)
        ether.loc[ether_match.index[mask], 'RES5'] = pd.Series(np.repeat(2.5, len(ether_match[mask])), index = ether_match.index[mask], dtype = ether['RES5'].dtype)
        ether.loc[ether_match.index[mask], 'FLUX5LIM'] = pd.Series(np.repeat(0, len(ether_match[mask])), index = ether_match.index[mask], dtype = ether['FLUX5LIM'].dtype)
        ether.loc[ether_match.index[mask], 'SOURCE5'] = pd.Series(np.repeat(source, len(ether_match[mask])), index = ether_match.index[mask], dtype = ether['SOURCE5'].dtype)

    elif catalogue in ['ned_1', 'ned_2', 'ned_5', 'ned_8', 'ned_15', 'ned_23', 'ned_43', 'ned_86', 'ned_230', 'ned_345', 'ned_xray']:
        ### Post-process catalogue ###
        # Uncertainty formatting
        new_data_match['NED Uncertainty'] = pd.to_numeric(new_data_match['NED Uncertainty'].str.replace(r'\+/-|<|>|\.{3,}', '', regex = True), errors = 'coerce')
        if catalogue == 'ned_xray':
            ### Post-process catalogue ###
            # Convert Jy to erg/s/cm^2
            new_data_match['Flux Density'] = new_data_match['Flux Density']*1e-23*new_data_match['Frequency']
            new_data_match['NED Uncertainty'] = new_data_match['NED Uncertainty']*1e-23*new_data_match['Frequency']

            ### Update ETHER ###
            # Fill/Update (lower resolution) X-ray flux detections
            mask = (((ether_match['FLUXXRAY'] != nodat) & (new_data_match['Flux Density'] > 0) & (ether_match['RESXRAY'] > new_data_match['Resolution']))
                    | ((ether_match['FLUXXRAY'] == nodat) & (new_data_match['Flux Density'] > 0)))
            ether.loc[ether_match.index[mask], 'FLUXXRAY'] = new_data_match['Flux Density'][mask].astype(ether['FLUXXRAY'].dtype)
            ether.loc[ether_match.index[mask], 'FLUXXRAYHI'] = (new_data_match['Flux Density'][mask] + new_data_match['NED Uncertainty'][mask]).astype(ether['FLUXXRAYHI'].dtype)
            ether.loc[ether_match.index[mask], 'FLUXXRAYLO'] = (new_data_match['Flux Density'][mask] - new_data_match['NED Uncertainty'][mask]).astype(ether['FLUXXRAYLO'].dtype)
            ether.loc[ether_match.index[mask], 'FLUXXRAYLIM'] = pd.Series(np.repeat(0, len(ether_match[mask])), index = ether_match.index[mask], dtype = ether['FLUXXRAYLIM'].dtype)
            ether.loc[ether_match.index[mask], 'FREQXRAY'] = new_data_match['Frequency'][mask].astype(ether['FREQXRAY'].dtype)
            ether.loc[ether_match.index[mask], 'RESXRAY'] = new_data_match['Resolution'][mask].astype(ether['RESXRAY'].dtype)
            ether.loc[ether_match.index[mask], 'PUBXRAY'] = pd.Series(np.repeat(source, len(ether_match[mask])), index = ether_match.index[mask], dtype = ether['PUBXRAY'].dtype)

            # Fill X-ray flux upper limits. Note: If an object has a 'NED Uncertainty' value but no 'Flux Density' in the photometry file, then the former is always an upper limit (catalogue.e., shows as < X)
            mask = (ether_match['FLUXXRAY'] == nodat) & new_data_match['Flux Density'].isna() & (new_data_match['NED Uncertainty'] > 0)
            ether.loc[ether_match.index[mask], 'FLUXXRAY'] = new_data_match['NED Uncertainty'][mask].astype(ether['FLUXXRAY'].dtype)
            ether.loc[ether_match.index[mask], 'FLUXXRAYLIM'] = pd.Series(np.repeat(1, len(ether_match[mask])), index = ether_match.index[mask], dtype = ether['FLUXXRAYLIM'].dtype)
            ether.loc[ether_match.index[mask], 'FREQXRAY'] = new_data_match['Frequency'][mask].astype(ether['FREQXRAY'].dtype)
            ether.loc[ether_match.index[mask], 'RESXRAY'] = new_data_match['Resolution'][mask].astype(ether['RESXRAY'].dtype)
            ether.loc[ether_match.index[mask], 'PUBXRAY'] = pd.Series(np.repeat(source, len(ether_match[mask])), index = ether_match.index[mask], dtype = ether['PUBXRAY'].dtype)

        else:
            ### Post-process catalogue ###
            # Convert Jy to mJy
            new_data_match['Flux Density'] = new_data_match['Flux Density']*1e3
            new_data_match['NED Uncertainty'] = new_data_match['NED Uncertainty']*1e3

            ### Update MASTER:
            # Fill/Update (lower resolution) radio flux detections
            mask = (((ether_match[f'FLUX{int(catalogue[4:])}'] != nodat) & (new_data_match['Flux Density'] > 0) & (ether_match[f'RES{int(catalogue[4:])}'] > new_data_match['Resolution']))
                    | ((ether_match[f'FLUX{int(catalogue[4:])}'] == nodat) & (new_data_match['Flux Density'] > 0)))
            ether.loc[ether_match.index[mask], f'FLUX{int(catalogue[4:])}'] = new_data_match['Flux Density'][mask].astype(ether[f'FLUX{int(catalogue[4:])}'].dtype)
            ether.loc[ether_match.index[mask], f'FLUX{int(catalogue[4:])}ERR'] = new_data_match['NED Uncertainty'][mask].astype(ether[f'FLUX{int(catalogue[4:])}ERR'].dtype)
            ether.loc[ether_match.index[mask], f'FLUX{int(catalogue[4:])}LIM'] = pd.Series(np.repeat(0, len(ether_match[mask])), index = ether_match.index[mask], dtype = ether[f'FLUX{int(catalogue[4:])}LIM'].dtype)
            ether.loc[ether_match.index[mask], f'RES{int(catalogue[4:])}'] = new_data_match['Resolution'][mask].astype(ether[f'RES{int(catalogue[4:])}'].dtype)
            ether.loc[ether_match.index[mask], f'SOURCE{int(catalogue[4:])}'] = pd.Series(np.repeat(source, len(ether_match[mask])), index = ether_match.index[mask], dtype = ether[f'SOURCE{int(catalogue[4:])}'].dtype)

            # Fills radio flux upper limits. Note: If an object has a 'NED Uncertainty' value but no 'Flux Density' in the photometry file, then the former is always an upper limit (catalogue.e., shows as < X)
            mask = (ether_match[f'FLUX{int(catalogue[4:])}'] == nodat) & new_data_match['Flux Density'].isna() & (new_data_match['NED Uncertainty'] > 0)
            ether.loc[ether_match.index[mask], f'FLUX{int(catalogue[4:])}'] = new_data_match['NED Uncertainty'][mask].astype(ether[f'FLUX{int(catalogue[4:])}'].dtype)
            ether.loc[ether_match.index[mask], f'FLUX{int(catalogue[4:])}LIM'] = pd.Series(np.repeat(1, len(ether_match[mask])), index = ether_match.index[mask], dtype = ether[f'FLUX{int(catalogue[4:])}LIM'].dtype)
            ether.loc[ether_match.index[mask], f'RES{int(catalogue[4:])}'] = new_data_match['Resolution'][mask].astype(ether[f'RES{int(catalogue[4:])}'].dtype)
            ether.loc[ether_match.index[mask], f'SOURCE{int(catalogue[4:])}'] = pd.Series(np.repeat(source, len(ether_match[mask])), index = ether_match.index[mask], dtype = ether[f'SOURCE{int(catalogue[4:])}'].dtype)
    
    elif catalogue[:3] == 'o3_':
        # Add OIII flux measurements in erg/s/cm^2
        mask = new_data_match[o3_flux_col] > 0
        if cf == 'lum':
            ether.loc[ether_match.index[mask], 'FLUXO3'] = nulnu_to_snu(10**new_data_match[o3_flux_col][mask], cosmo.luminosity_distance(ether_match['Z'][mask]).value, 5.98e14)*1e-26*5.98e14
        else:
            ether.loc[ether_match.index[mask], 'FLUXO3'] = new_data_match[o3_flux_col][mask]*cf

        # Add OIII flux measurements errors in erg/s/cm^2
        if o3_flux_err_col != '':
            if cf == 'lum':
                ether.loc[ether_match.index[mask], 'FLUXO3ERR'] = nulnu_to_snu(10**new_data_match[o3_flux_err_col][mask], cosmo.luminosity_distance(ether_match['Z'][mask]).value, 5.98e14)*1e-26*5.98e14
            else:
                mask = new_data_match[o3_flux_err_col] > 0
                ether.loc[ether_match.index[mask], 'FLUXO3ERR'] = new_data_match[o3_flux_err_col][mask]*cf

        # Add LIM and reference
        ether.loc[ether_match.index[mask], 'FLUXO3LIM'] = 0
        ether.loc[ether_match.index[mask], 'SOURCEO3'] = source
    
    # Add JETPUB for objects that matched to catalogues of sources with known radio jets
    elif catalogue[:4] == 'jet_':
         ether.loc[ether_match.index, 'JETPUB'] = source

# Add new total numbers and delta to comparison DataFrame
ether = ether.fillna(nodat)
comparison['TOTALNEW'] = [len(ether), len(ether[ether['ALTNAME'] != '']), len(ether[ether['Z'] != nodat]), len(ether[ether['DIST'] != nodat]), len(ether[ether['AGNTYPE'] != nodat]), len(ether[ether['T'] != nodat])] + [len(ether[ether[f'FLUX{freq}'] != nodat]) for freq in [1, 2, 5, 8, 15, 23, 43, 86, 230, 345, 'XRAY', 'O3']]
comparison['DELTA'] = comparison['TOTALNEW'] - comparison['TOTALORG']
comparison.to_csv('/home/ether/ethersample/three-query-python/out/update_ether_log.csv', index = False)

# Save updated ETHER FITS file
ether = Table.from_pandas(ether)
ether.write('/home/ether/ethersample/shared-files/three-query-python.fits', format = 'fits', overwrite = True)

print("\nScript execution completed successfully!\n")