import pandas as pd
from astroquery.ipac.ned import Ned

ether_fp = pd.read_csv('~/ethersample/shared-files/ether-fp.csv', usecols = ['ONAME'])
for i in ether_fp.index[:1]:
    query_data = Ned.get_table(ether_fp['ONAME'][i], table = 'diameters').to_pandas()
print(query_data.keys()) # NED Major Axis is in arcsecond