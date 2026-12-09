import numpy as np
from pprint import pprint
import json

import os
import glob
import shutil
import matplotlib.pyplot as plt
from astropy.io import fits
from astropy.wcs import WCS
from astropy.coordinates import SkyCoord
import astropy.units as u
from matplotlib.patches import Circle
from astropy.table import Table

import numpy as np
import matplotlib.pyplot as plt
from astropy.io import fits
from astropy.wcs import WCS
from astropy.coordinates import SkyCoord
from astropy.nddata import Cutout2D
import astropy.units as u
from matplotlib.patches import Circle
from astropy.table import Table
from Functions import *
from ImageScience import ImageScience
import xarray as xr


def build_base_table():
    """
    Creates an Astropy Table with sample astronomical data.
    Includes units, metadata, and basic validation.
    """
    try:
        # Example data: Star name, spectral type, temperature, radius
        table_index = range(len(table))
        ages = list(table['best.stellar.age_m_star'])
        masses = list(table['mass'])
        ras = list(table['ra'])
        decs = list(table['dec'])
        radius = list(table['radius'])
        galaxy = list(table['galaxy'])

        # Build table with units
        table = Table(
            [
                table_index,
                galaxy,
                ages,
                masses,
                ras,
                decs,
                radius
            ],
            names=("idx", "galaxy", "age", "mass", "ra", "dec", "radius"),
            meta={"Description": "Simplified Cluster Table"}
        )

        return table

    except Exception as e:
        print(f"Error creating table: {e}")
        return None



table_file = '/project/galaxies/tjuchau/data_files/Kiana_Cluster_Files/full_table_updated.csv'
table = Table.read(table_file)
output_file = '/project/galaxies/tjuchau/data_files/Kiana_Cluster_Files/full_analysis_table.csv'
out_table = build_base_table()
out_table.add_column()
current_galaxy = None
for i, row in enumerate(table):
    try:
        galaxy_name = table[i]['galaxy']
        if galaxy_name != current_galaxy:
            print(f'Loading {row["galaxy"]} object')
            try:
                del obj
                gc.collect()
            except:
                print()
            if row['galaxy'] == 'ngc1433':
                obj = ImageScience.load_object('/project/galaxies/tjuchau/data_files/Custom_objects/ngc1433_im.pkl')
            elif row['galaxy'] == 'ngc1512':
                obj = ImageScience.load_object('/project/galaxies/tjuchau/data_files/Custom_objects/ngc1512_im.pkl')
            elif row['galaxy'] == 'ngc1672':
                obj = ImageScience.load_object('/project/galaxies/tjuchau/data_files/Custom_objects/ngc1672_im.pkl')
            elif row['galaxy'] == 'M51':
                obj = ImageScience.load_object('/project/galaxies/tjuchau/data_files/Custom_objects/m51_im.pkl')
            current_galaxy = row['galaxy']
    except:
        print('try again')
    try:
        pa_EW, pa_flux, _, _, _ = obj.get_equivalent_width('pa_full', 'pa_cont', [row['ra'], row['dec']], row['radius']*u.arcsec, 0.1*u.arcsec, buffer=0.1*u.arcsec)
        '''if row['EW_187'] == pa_EW.value:
            print(f'Caught up at row {i}')
            break'''
        out_table[i]['EW_187'] = pa_EW.value
    except:
        print(f'row {i} has no valid pa_EW')
    ha_EW, ha_flux, _, _, _ = obj.get_equivalent_width('ha_full', 'ha_cont', [row['ra'], row['dec']], row['radius']*u.arcsec, 0.1*u.arcsec, buffer=0.1*u.arcsec)
    out_table[i]['EW_658'] = ha_EW.value
    #print(f'Done with row {i} *************************************')

    try:
        out_table.write(output_file, format='csv', overwrite=True)
        print(f"Done with row {i} Table successfully saved to {output_file}")
    except Exception as e:
        print(f"Error saving table: {e}")
try:
    table.write(output_file, format='csv', overwrite=True)
    print(f"Full Table successfully saved to {output_file}")
except Exception as e:
    print(f"Error saving table: {e}")
