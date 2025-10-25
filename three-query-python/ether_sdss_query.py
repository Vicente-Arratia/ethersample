'''
Query objects in the ETHER sample to the SDSS DR18 database.
'''
import os
import time
import pandas as pd
import astropy.units as u
from astropy.table import Table
from astroquery.sdss import SDSS
from astropy.coordinates import SkyCoord
from requests.exceptions import ReadTimeout
from astroquery.exceptions import TimeoutError
from requests.exceptions import ConnectionError
from astroquery.exceptions import RemoteServiceError
from astropy.io.ascii.core import InconsistentTableError

def safe_save(data, filename):
    '''
    Atomic file save to avoid data loss/corruption in case of power outages or process interruptions
    
    Parameters
    ----------
    data: pd.DataFrame
        Pandas DataFrame containing data to save
    filename: str
        Name of the file to save

    Returns
    -------
    Safely saved file
    '''
    temp_filename = filename + '.tmp'
    data.drop_duplicates(ignore_index = True, inplace = True)
    data.to_csv(temp_filename, index = False)
    os.replace(temp_filename, filename)

nodat = 9876543

# Create directory to store output data:
path = os.path.abspath(os.path.dirname(__file__))
try:
    os.mkdir(path+'/out')
except FileExistsError:
    pass

# Read input ETHER FITS file:
ether = Table.read(path+'/../shared-files/ether-1p0.fits')
ether = ether.to_pandas()
ether = ether[(ether['RA'] != nodat) & (ether['DEC'] != nodat)] # Discard objects without coordinates

# Read/Create list of objects who have already been queried:
try:
    qsl = pd.read_csv(path+'/out/ether_sdss_qsl.csv', float_precision = 'round_trip')
    qsl_coords = SkyCoord(ra = qsl['RA'], dec = qsl['DEC'], unit = 'deg')
    ether_coords = SkyCoord(ra = ether['RA'], dec = ether['DEC'], unit = 'deg')
except FileNotFoundError:
    qsl = pd.DataFrame()

# Crossmatch ETHER to list of already queried objects, if available:
if qsl.empty:
    query_mode = 'new'
else:
    query_mode = 'new'
    # query_mode = input("\nWould you like to query 'new' objects (those not queried before; default) or 'empty' objects (those previously queried but returned no results)?: ")
    idx, d2d, d3d = ether_coords.match_to_catalog_sky(qsl_coords)
    xmatch = d2d < 1*u.arcsec
    if query_mode != 'empty':
        ether = ether[~xmatch]
    else:
        ether = ether[xmatch]
        ether = ether[qsl.iloc[idx[xmatch]].set_index(ether.index)['FLAG'] == 0]

# Read/Create output file to concatenate processed queries to:
try:
    output = pd.read_csv(path+'/out/ether_sdss_query.csv', float_precision = 'round_trip')
except FileNotFoundError:
    output = pd.DataFrame()

# Define list of columns to extract from SDSS SpecObj table:
cols = ['ra', 'dec', 'class', 'subClass', 'z', 'zErr', 'velDisp', 'velDispErr']

# Query:
print(f'\n{len(ether)} objects will be queried.\n')
for i in ether.index[:]:
    # time.sleep(2) # Goes to sleep for 2 seconds to respect SDSS automated query guidelines and avoid getting banned
    pos = SkyCoord(ra = ether['RA'][i], dec = ether['DEC'][i], unit = 'deg')
    try:
        # Change matching radius based on redshift
        try:
            if ether['Z'][i] > 0.05:
                query = SDSS.query_region(pos, radius = 3*u.arcsec, spectro = True, specobj_fields = cols, data_release = 18)
            else:
                query = SDSS.query_region(pos, radius = 10*u.arcsec, spectro = True, specobj_fields = cols, data_release = 18)
        except InconsistentTableError: # This occurs when it does not found data within the initial search radius
            query = SDSS.query_region(pos, radius = 10*u.arcsec, spectro = True, specobj_fields = cols, data_release = 18)

        # Update queried sources list based on query output (FLAG = 0 means query was empty, FLAG = 1 means query was not empty):
        if query is None:
            if query_mode != 'empty':
                qsl.loc[len(qsl), ['RA', 'DEC', 'FLAG']] = [ether['RA'][i], ether['DEC'][i], 0]
        else:
            query = query.to_pandas()
            if query.empty:
                if query_mode != 'empty':
                    qsl.loc[len(qsl), ['RA', 'DEC', 'FLAG']] = [ether['RA'][i], ether['DEC'][i], 0]
            else:
                if query_mode != 'empty':
                    qsl.loc[len(qsl), ['RA', 'DEC', 'FLAG']] = [ether['RA'][i], ether['DEC'][i], 1]
                else: # If a previously empty query now returned a table with data, then change the FLAG to 1
                    idx, d2d, d3d = pos.match_to_catalog_sky(qsl_coords)
                    qsl.loc[[idx], ['RA', 'DEC', 'FLAG']] = [ether['RA'][i], ether['DEC'][i], 1]
                
                # Process query:
                if query[query['class'] != "b'STAR'"].empty: # If only stars were found, then skip the file
                    continue
                else:
                    p_query = query[query['class'] != "b'STAR'"].copy() # Keep only non-stars
                    
                    # Add separation column:
                    tpos = []
                    for k in p_query.index:
                        tpos.append(SkyCoord(ra = p_query['ra'][k], dec = p_query['dec'][k], unit = 'deg'))
                    sep = [pos.separation(tpos[l]).arcsecond for l in p_query.index]
                    p_query['separation'] = sep

                    # Keep rows with a z and/or sigma value:
                    if p_query[(p_query['z'].notna()) | (p_query['velDisp'].notna())].empty == False:
                        p_query = p_query[(p_query['z'].notna()) | (p_query['velDisp'].notna())]
                        
                        # Keep rows with both and pick the one with the lowest separation
                        if p_query[(p_query['z'].notna()) & (p_query['velDisp'].notna())].empty == False:
                            p_query = p_query[(p_query['z'].notna()) & (p_query['velDisp'].notna())]
                            p_query = p_query.loc[[p_query['separation'].idxmin()]]
                        
                        # Keep rows with velocity dispersion and pick the one with the lowest separation
                        elif p_query[p_query['velDisp'].notna()].empty == False:
                            p_query =  p_query[p_query['velDisp'].notna()]
                            p_query = p_query.loc[[p_query['separation'].idxmin()]]
                        
                        # Keep rows with redshift and pick the one with the lowest separation
                        else: 
                            p_query =  p_query[p_query['z'].notna()]
                            p_query = p_query.loc[[p_query['separation'].idxmin()]]
                    
                    # Keep the one with less separation
                    else:
                        p_query = p_query.loc[[p_query['separation'].idxmin()]]

                    # Concatenate to full file:
                    output.loc[len(output), p_query.keys()] = p_query.iloc[0]
                    safe_save(output, path+'/out/ether_sdss_query.csv')
    
    except(RemoteServiceError, TimeoutError, FileNotFoundError, ConnectionError, ReadTimeout, KeyError, InconsistentTableError, OSError): # If query fails then just flag it as if it returned an empty table
        if query_mode != 'empty':
            qsl.loc[len(qsl), ['RA', 'DEC', 'FLAG']] = [ether['RA'][i], ether['DEC'][i], 0]
    
    # Save new/updated list of queried sources
    safe_save(qsl, path+'/out/ether_sdss_qsl.csv')

print("Script execution completed successfully!")