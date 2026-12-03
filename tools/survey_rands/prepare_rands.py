import numpy as np
import os
from scipy.io import FortranFile as FF
#astropy
from astropy.io import fits
from astropy.coordinates import SkyCoord
from astropy.cosmology import FlatLambdaCDM
import astropy.units as u
from astropy.table import Table, vstack

#constants and cosmology
c = 299792. #km/s
h = 0.678
omega_m = 0.31
cosmo = FlatLambdaCDM(H0=100*h, Om0=omega_m)

#read data ###################
#path to the galaxy survey data

#### ABACCUS MOCKS
mock_path = 'DESI/BGS_RANDS_DR1_LSS/'
out_name = './STORAGE/BGS_rands.dat'

file_list = []
nfiles = 18
#NGC files
for ifile in range(nfiles):
    print('file', ifile+1)
    file_list.append('./'+mock_path+f'BGS_ANY_NGC_{ifile}_clustering.ran.fits')


mock_tables = [Table.read(f) for f in file_list]
mock_combined_data = vstack(mock_tables)
mock_ra = mock_combined_data['RA']
mock_dec = mock_combined_data['DEC']
mock_z = mock_combined_data['Z']
mock_weights = mock_combined_data['WEIGHT_FKP']*mock_combined_data['WEIGHT']
print('z input range', np.min(mock_z), np.max(mock_z))
#########################################

#####################################
#comoving distance for each galaxy
#####################################
mock_dc = cosmo.comoving_distance(mock_z)
mock_dc = mock_dc.value
#####################################

###############################
#perform a cut in redshift space
z_low = 0.1
z_high = 0.3
d_low = cosmo.comoving_distance(z_low).value
d_high = cosmo.comoving_distance(z_high).value

print('Cutting at z : ', z_low, z_high, ' d (Mpc) : ', d_low, d_high)
print('Number of mocks before cut', len(mock_ra))

#mocks
cond_mock = np.logical_and(mock_z < z_high, mock_z > z_low)
mock_ra_cut = mock_ra[cond_mock]
mock_dec_cut = mock_dec[cond_mock]
mock_dc_cut = mock_dc[cond_mock]
mock_weights_cut = mock_weights[cond_mock]
print('Number of mocks after cut', len(mock_ra_cut))
###############################

###############################
#extract x, y, z
coords_mock = SkyCoord(mock_ra_cut , mock_dec_cut , mock_dc_cut)
xmock,ymock,zmock = coords_mock.cartesian.x.value, coords_mock.cartesian.y.value, coords_mock.cartesian.z.value
###############################

if os.path.exists(out_name):
    os.remove(out_name)

with FF(out_name, 'w') as f:
    f.write_record(np.int32(len(xmock)))
    f.write_record(xmock.astype(np.float32))
    f.write_record(ymock.astype(np.float32))
    f.write_record(zmock.astype(np.float32)) 
    f.write_record(mock_weights_cut.astype(np.float32))
