'''
Query objects in the ETHER sample to the SIMBAD database.
'''
import os
import time
import pandas as pd
import astropy.units as u
from astropy.table import Table
from astroquery.simbad import Simbad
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
    qsl = pd.read_csv(path+'/out/ether_simbad_qsl.csv', float_precision = 'round_trip')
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
    output = pd.read_csv(path+'/out/ether_simbad_query.csv', float_precision = 'round_trip')
except FileNotFoundError:
    output = pd.DataFrame()
    
# Define list of VOTABLE fields to extract from SIMBAD:
Simbad.reset_votable_fields()
Simbad.add_votable_fields('ra(d)', 'dec(d)', 'otype', 'mt', 'z_value(SIMBAD)', 'bibcodelist', 'distance_result', 'distance')
Simbad.remove_votable_fields('main_id', 'coordinates')

# Define object types to keep during processing:
keep = ['PartofG','GinCl','BClG','GinGroup','GinPair','RadioG','HII_G','LSB_G','AGN_Candidate',
'QSO_Candidate','Blazar_Candidate','BLLac_Candidate','EmG','StarburstG','BlueCompG','AGN','LINER',
'Seyfert','Seyfert_1','Seyfert_2','Blazar','BLLac','OVV','QSO'] # Object types to keep

# Query:
print(f'\n{len(ether)} sources will be queried.\n')
for i in ether.index[:]:
    # time.sleep(2) # Goes to sleep for 2 seconds to respect SIMBAD automated query guidelines and avoid getting banned
    pos = SkyCoord(ra = ether['RA'][i], dec = ether['DEC'][i], unit = 'deg')
    try:
        # Change matching radius based on redshift
        try:
            if ether['Z'][i] > 0.05:
                query = Simbad.query_region(pos, radius = 3*u.arcsec)
            else:
                query = Simbad.query_region(pos, radius = 10*u.arcsec)
        except InconsistentTableError:
            query = Simbad.query_region(pos, radius = 10*u.arcsec)

        # Update queried sources list based on query output (FLAG = 0 means query was empty, FLAG = 1 means query was not empty):
        if query is None:
            if query_mode != 'empty':
                qsl.loc[len(qsl), ['RA', 'DEC', 'FLAG']] = [ether['RA'][i], ether['DEC'][i], 0]
        else:
            try:
                query = query.to_pandas()
            except ValueError: # This exception aims to handle errors when trying to convert a table with multidimensional columns to a Pandas DataFrame
                if query_mode != 'empty':
                    qsl.loc[len(qsl), ['RA', 'DEC', 'FLAG']] = [ether['RA'][i], ether['DEC'][i], 0]
                    continue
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
                # Drop rows with '+' as a coordinate
                p_query = query.drop(query[(query['RA_d'] == '+') | (query['DEC_d'] == '+')].index)
                if p_query.empty:
                    continue
                else:
                    # Keep only objects that are in the allowed object type list
                    p_query = query[query['OTYPE'].isin(keep)].copy()
                    if p_query.empty:
                        continue
                    else:
                        if p_query[p_query['DISTANCE_RESULT'] < 1].empty:
                            if p_query[p_query['DISTANCE_RESULT'] < 2].empty:
                                # Pick the highest biblist:
                                p_query = p_query.loc[[p_query['BIBLIST'].idxmax()]]
                            else:
                                # Pick the second lowest separation and highest biblist:
                                p_query = p_query[p_query['DISTANCE_RESULT'] < 2]
                                p_query = p_query.loc[[p_query['BIBLIST'].idxmax()]]
                        else:
                            # Pick the lowest separation and highest biblist:
                            p_query = p_query[p_query['DISTANCE_RESULT'] < 1]
                            p_query = p_query.loc[[p_query['BIBLIST'].idxmax()]]

                        # Concatenate to full file:
                        output.loc[len(output), p_query.keys()] = p_query.iloc[0]
                        safe_save(output, path+'/out/ether_simbad_query.csv')
        
    except (RemoteServiceError, TimeoutError, FileNotFoundError, ConnectionError, ReadTimeout, KeyError): # If query fails then just flag it as if it returned an empty table
        if query_mode != 'empty':
            qsl.loc[len(qsl), ['RA', 'DEC', 'FLAG']] = [ether['RA'][i], ether['DEC'][i], 0]
    
    # Save new/updated list of queried sources
    safe_save(qsl, path+'/out/ether_simbad_qsl.csv')

print("Script execution completed successfully!")