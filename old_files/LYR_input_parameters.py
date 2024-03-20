############################
### LYR input parameters ###
############################

import numpy as np
print('\nReading catalogues and parameters..')

# f(r) searching radius:
r_fr = 5 # in arcsec
# total(m) searching radius:
r_in_tm = 2 # in arcsec
# LR searching radius for FR
r_lr = 5 #in arcsec

# n(m) annulus searching annulus:
r_min_nm = 5   # in arcsec
r_max_nm = 30

# distributions bins:
distrib_bins = 21

# results:
path_LR = '/path/to/the/code/'
path_output = path_LR + 'output/'
path_images = path_output + 'images/'

# sigma finder (0 = static pos. error; 1 == single source errors; 2 == 1 sigma mean errror):
output_cat_type = 0

# input catalog type (0 = static pos. error; 1 == single source errors; 2 == 1 sigma mean errror):
input_cat_type = 0

# catalogues parameters:
noxy = -99. # coords of undetected sources
nomag = -99. # mag/fluxes of undetected sources

# python interactions
iwp = True
save_images = True
save_output = True

# sdding string to all output images
add_str = ''
# adding string to images titles
add_title = add_str

# out catalog and info
filename_LR = 'LR_' + add_str + '.txt'
filename_outinfo = 'LR_outinfo_' + add_str + '.txt'


############################################################### import data ########
# coordinates in degrees

# Input catalogue:
file_input = "/path/to/the/catalog/catalog.txt"
data_input = np.genfromtxt(file_input)
ID_input = np.array(data_input[:,0])
ra_input = np.array(data_input[:,1])
dec_input = np.array(data_input[:,2])
mag_input = np.array(data_input[:,7])
if (input_cat_type == 1) or (input_cat_type == 2):
	ra_err_input = np.array(data_input[:,4])
	dec_err_input = np.array(data_intput[:,5])	

# Output catalogue:
file_output = "/path/to/the/catalog/catalog.txt"
data_output = np.genfromtxt(file_output)
ID_output = np.array(data_output[:,0])
ra_output = np.array(data_output[:,1])
dec_output = np.array(data_output[:,2])
ra_err_output = np.array(data_output[:,4])
dec_err_output = np.array(data_output[:,5])


#---------------------------------------------------------------------- errors/sigmas ------
# Sigma input (primary catalog):
ID_input_s = ID_input
ra_input_s = ra_input
dec_input_s = dec_input
mag_input_s = mag_input

if input_cat_type == 0:
	sigma_input = 0.2 

elif input_cat_type == 1:
	ra_input_s_err = ra_err_input
	dec_input_s_err = dec_err_input

elif input_cat_type == 2:
	ra_input_s_err = np.mean(ra_err_input)
	dec_input_s_err = np.mean(dec_err_input)


# Sigma output (secondary catalog):
ID_output_s = ID_output
ra_output_s = ra_output
dec_output_s = dec_output

if output_cat_type == 0:
	sigma_output = 1.0 

elif output_cat_type == 1:
	ra_output_s_err = np.array(ra_err_output)
	dec_output_s_err = np.array(dec_err_output)

elif output_cat_type == 2:
	ra_output_s_err = np.mean(np.array(ra_err_output[ra_err_output!=noxy]))
	dec_output_s_err = np.mean(np.array(dec_err_output[dec_err_output!=noxy]))

print('... done.\n')
