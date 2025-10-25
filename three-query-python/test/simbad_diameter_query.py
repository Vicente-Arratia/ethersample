import pandas as pd
from astroquery.simbad import Simbad
from astropy.coordinates import Angle

ether_fp = pd.read_csv('~/ethersample/shared-files/ether-fp.csv', usecols = ['ONAME'])
Simbad.add_votable_fields('dim_majaxis') # arcminutes
for i in ether_fp.index[:2]:
    query_data = Simbad.query_object(ether_fp['ONAME'][i]).to_pandas()
    query_data['GALDIM_MAJAXIS'] = Angle(query_data['GALDIM_MAJAXIS'], unit = 'arcmin').arcsecond
# print(Simbad.list_votable_fields())
# print(query_data.keys())