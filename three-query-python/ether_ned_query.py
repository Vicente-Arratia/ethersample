'''
Query objects in the ETHER sample to the NED database.
'''
import os
import numpy as np
import pandas as pd
import astropy.units as u
from astropy.table import Table
from astroquery.ipac.ned import Ned
from astropy.coordinates import SkyCoord
from requests.exceptions import ReadTimeout
from astroquery.exceptions import TimeoutError
from requests.exceptions import ConnectionError
from astroquery.exceptions import TableParseError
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
    '''
    temp_filename = filename + '.tmp'
    data.drop_duplicates(ignore_index = True, inplace = True)
    data.to_csv(temp_filename, index = False)
    os.replace(temp_filename, filename)

# Add function to force sync files to disk
def force_sync(filepath):
    '''
    Force sync file to disk using fsync
    
    Parameters
    ----------
    filepath: str
        Path to file that needs to be synced
    '''
    with open(filepath, 'a') as f:
        os.fsync(f.fileno())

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
    qsl = pd.read_csv(path+'/out/ether_ned_qsl.csv', float_precision = 'round_trip')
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
    output = pd.read_csv(path+'/out/ether_ned_query.csv', float_precision = 'round_trip')
except FileNotFoundError:
    output = pd.DataFrame()
        
# List of key frequencies to extract photometry (keyfreqs), valid passband list (masterpb), and generic passband resolutions list (respb):
keyfreqs = ['1.4', '2.2', '4.8', '8.6', '15', '23', '43', '86', '230', '345', 'xray']
masterpb = ['EHT', 'GMVA', 'VLBA', 'VLBI', 'EVN', 'LBA', 'MERLIN', 'ALMA', 'VLA', 'PdBI', 'NOEMA', 'SMA', 'ATCA', 'FIRST', 'GBI', 'NVSS', 'Effelsberg', 'JCMT', 'SCUBA', 'OVRO', 'NRAO', 'Chandra', 'XMM', 'Swift', 'ASCA', 'BeppoSAX','']
respb = [1e-5, 0.0086, 0.008, 0.008, 0.001, np.nan, 0.3, 230, 8, 460, 1, 460, 7, 7, np.nan, 63, 700, 5000, 5000, 460, 20, 1, 5, 18, 30, 75, np.nan]

# Create file to store photometry results:
for freq in keyfreqs:
    if f'ether_ned_phot_{freq}.csv' not in os.listdir(path+'/out'):
        pd.DataFrame(columns = ['No.','Observed Passband','Photometry Measurement','Uncertainty','Units','Frequency','Flux Density','Upper limit of uncertainty','Lower limit of uncertainty','Upper limit of Flux Density','Lower limit of Flux Density','NED Uncertainty','NED Units','Refcode','Significance','Published frequency','Frequency Mode','Coordinates Targeted','Spatial Mode','Qualifiers','Comments','Object Name']).to_csv(path+f'/out/ether_ned_phot_{freq}.csv', index = False)

# Define object types to keep during processing:
keep = ['G','GPair','GTrpl','G_Lens','PofG','QSO','RadioS'] # Object types to keep. See: https://ned.ipac.caltech.edu/help/ui/nearposn-list_objecttypes?popup=1

# Query:
print(f'\n{len(ether)} sources will be queried.')
counter = 0  # Add counter for fsync operations
for i in ether.index[:]:
    counter += 1  # Increment counter
    pos = SkyCoord(ra = ether['RA'][i], dec = ether['DEC'][i], unit = 'deg')
    try:
        # Change matching radius based on redshift
        try:
            if ether['Z'][i] > 0.05:
                query = Ned.query_region(pos, radius = 3*u.arcsec)
            else:
                query = Ned.query_region(pos, radius = 10*u.arcsec)
        except InconsistentTableError:
            query = Ned.query_region(pos, radius = 10*u.arcsec)

        # Update queried sources list based on query output (FLAG = 0 means query was empty, FLAG = 1 means query was not empty):
        if query is None:
            if query_mode != 'empty':
                qsl.loc[len(qsl), ['RA', 'DEC', 'FLAG', 'PHOT_FLAG']] = [ether['RA'][i], ether['DEC'][i], 0, 0]
        else:
            query = query.to_pandas()
            if query.empty:
                if query_mode != 'empty':
                    qsl.loc[len(qsl), ['RA', 'DEC', 'FLAG', 'PHOT_FLAG']] = [ether['RA'][i], ether['DEC'][i], 0, 0]
            else:
                if query_mode != 'empty':
                    qsl.loc[len(qsl), ['RA', 'DEC', 'FLAG', 'PHOT_FLAG']] = [ether['RA'][i], ether['DEC'][i], 1, 0]
                else: # If a previously empty query now returned a table with data, then change the FLAG to 1
                    idx, d2d, d3d = pos.match_to_catalog_sky(qsl_coords)
                    qsl.loc[[idx], ['RA', 'DEC', 'FLAG', 'PHOT_FLAG']] = [ether['RA'][i], ether['DEC'][i], 1, 0]
                
                # Process query:
                p_query = query[query['Type'].isin(keep)].copy() # p_query stands for processed query
                if p_query.empty:
                    continue
                else:
                    if p_query[p_query['Separation'] < 1].empty:
                        if p_query[p_query['Separation'] < 2].empty:
                            # Pick the highest separation and highest number of references:
                            p_query = p_query.loc[[p_query['References'].idxmax()]]
                        else:
                            # Pick second lowest separation and highest number of references:
                            p_query = p_query[p_query['Separation'] < 2]
                            p_query = p_query.loc[[p_query['References'].idxmax()]]
                    else:
                        # Pick the lowest separation and highest number of references:
                        p_query = p_query[p_query['Separation'] < 1]
                        p_query = p_query.loc[[p_query['References'].idxmax()]]
                    
                    # Concatenate to full file:
                    output.loc[len(output), p_query.keys()] = p_query.iloc[0]
                    safe_save(output, path+'/out/ether_ned_query.csv')

                    # Photometry query:
                    try:
                        oname = p_query['Object Name'].iloc[0]
                        phot_query = Ned.get_table(oname, table = 'photometry')
                        if phot_query is None:
                            continue
                        else:
                            phot_query = phot_query.to_pandas()
                            if phot_query.empty:
                                continue
                            else:
                                # Add columns with ETHER coordinates and NED object name:
                                phot_query['Object Name'], phot_query['RA'], phot_query['DEC'] = oname, p_query.iloc[0]['RA'], p_query.iloc[0]['DEC']
                                if query_mode != 'empty':
                                    qsl.loc[len(qsl)-1, ['RA', 'DEC', 'FLAG', 'PHOT_FLAG']] = [ether['RA'][i], ether['DEC'][i], 1, 1]
                                else:
                                    qsl.loc[[idx], ['RA', 'DEC', 'FLAG', 'PHOT_FLAG']] = [ether['RA'][i], ether['DEC'][i], 1, 1]
                                
                                # Keep broad-band measurements only:
                                line_mask = (phot_query['NED Units'] == 'Jy') & pd.Series(['Broad-band measurement' in j for j in phot_query['Frequency Mode']], dtype = 'bool')
                                if phot_query[line_mask].empty:
                                    continue
                                else:
                                    phot_query = phot_query[line_mask]
                                    # Extract best x-ray and radio data:
                                    for freq in keyfreqs:
                                        # Read file to concatenate photometry to:
                                        combined_photometry = pd.read_csv(path+f'/out/ether_ned_phot_{freq}.csv')
                                        # Mask to keep only rows within key frequency range:
                                        if freq == 'xray':
                                            mask = (phot_query['Frequency'] >= 4.83e17) & (phot_query['Frequency'] <= 2.41e18)
                                        else:
                                            mask = (phot_query['Frequency'] >= (float(freq)*1e9 - (float(freq)*1e9*0.1))) & (phot_query['Frequency'] <= (float(freq)*1e9 + (float(freq)*1e9*0.1)))
                                        
                                        freq_phot = phot_query[mask].copy()
                                        if freq_phot.empty:
                                            continue
                                        else:
                                            # Pick highest resolution passband:
                                            for pb, res in zip(masterpb, respb):
                                                pb_mask = [pb in i for i in freq_phot['Observed Passband'].astype(str)]
                                                if freq_phot[pb_mask].empty:
                                                    continue
                                                else:
                                                    freq_phot = freq_phot[pb_mask]
                                                    
                                                    # Add resolution column:
                                                    if (np.isnan(res)) | (pb in masterpb[-6:-1]):
                                                        freq_phot['Resolution'] = res
                                                    elif pb in masterpb[:-6]:
                                                        freq_phot['Resolution'] = res/(freq_phot['Frequency']*1e-9)
                                                    
                                                    # Pick row that indicates that the flux measurement comes from the core of the galaxy:
                                                    if freq_phot[freq_phot['Qualifiers'].isin(['Nuclear flux', 'Core flux', 'Nucleus flux'])].empty is False:
                                                        combined_photometry.loc[len(combined_photometry), freq_phot.keys()] = freq_phot[freq_phot['Qualifiers'].isin(['Nuclear flux', 'Core flux', 'Nucleus flux'])].iloc[0]
                                                        break
                                                    # Pick the first row:
                                                    else:
                                                        combined_photometry.loc[len(combined_photometry), freq_phot.keys()] = freq_phot.iloc[0]
                                                        break
                                            safe_save(combined_photometry, path+f'/out/ether_ned_phot_{freq}.csv')
                    except (RemoteServiceError, TimeoutError, ConnectionError, ReadTimeout, FileNotFoundError, KeyError, TableParseError):
                        continue
    except (RemoteServiceError, TimeoutError, ConnectionError, ReadTimeout, FileNotFoundError, KeyError): # If query fails then just flag it as if it returned an empty table
        if query_mode != 'empty':
            qsl.loc[len(qsl), ['RA', 'DEC', 'FLAG', 'PHOT_FLAG']] = [ether['RA'][i], ether['DEC'][i], 0, 0]
    
    # Save new/updated list of queried sources
    safe_save(qsl, path+'/out/ether_ned_qsl.csv')
    
    # Force sync every 100 iterations
    if counter % 100 == 0:
        force_sync(path+'/out/ether_ned_qsl.csv')
        if not output.empty:
            force_sync(path+'/out/ether_ned_query.csv')
        for freq in keyfreqs:
            force_sync(path+f'/out/ether_ned_phot_{freq}.csv')

print("Script execution completed successfully!")