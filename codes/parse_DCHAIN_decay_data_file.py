'''
Created on May 14, 2019

@author: Hunter
'''
'''
The purpose of this code is to determine what nuclides are missing from the two files:
    - lib_ec - beta+/electron capture ratio library
    - dose_rate_coeff.dat - activity-to-dose conversion factor library
that are present in the decay data library being used (JENDL-DDF-2015).

lib_ec should have all nuclides for which beta+/EC decays occur.  Thus, the DCHAIN
decay data file must be scanned to determine which isotopes are present that undergo
this decay mode.

dose_rate_coeff.bat should contain entries for every isotope present in the library.
Stable isotopes have a value of zero.

Since the DCHAIN decay data file must be scanned anyways, this presents the opportunity
to extract whatever other useful information is desired such as the data needed for the 
human-readable decay data file.

(This may also be in the neighborhood of the easiest way to edit decay data?)

'''

import numpy as np
import os
import sys
import matplotlib.pyplot as plt
import time
import re

# Functions

def find(target, myList):
    for i in range(len(myList)):
        if myList[i] == target:
            return i

def scan_folder_for_file(path,filename):
    file_found = False
    #for entry in os.scandir(final_exp_folder_path):
    for root, dirs, files in os.walk(path):
        for name in files:
            if name == filename:
                file_found = True
                return file_found
    return file_found

# Timer start
start = time.time()

# Folder containing all other relevant paths to this script
base_local_path = r"C:\work\\"
base_projectdir_path = base_local_path + r"JAEA_postdoc\Induced_Activity_Project\DCHAIN_data_formatting\DCHAIN_data_files\\"

# Specify relative paths to files to be searched and compared
#decay_data_DCHAIN_lib_path = base_projectdir_path + r"jendlddf2015-pure"
new_decay_lib_name = r"ENDF-B-VIIIp0_decay"
decay_data_DCHAIN_lib_path = base_projectdir_path + new_decay_lib_name
ec_lib_path                = base_projectdir_path + r"ORIGINAL_lib_ec"
activity_to_dose_lib_path  = base_projectdir_path + r"ORIGINAL_dose_rate_coeff.dat"

compare_EC_decays = True
compare_activity_to_dose_lists = True


print('Parsing files...     ({:0.2f} seconds elapsed)'.format(time.time()-start))

# Get list of nuclide identifies present in ec_lib file
if compare_EC_decays:
    ec_lib_nuclides = []
    f = open(ec_lib_path)
    for line in f:
        ec_lib_nuclides.append(line[1:7])
        # For science, test values
        #Ib, Ie = float(line[9:19].replace('          ','0.0')), float(line[21:31].replace('          ','0.0'))
        #print(Ib+Ie)
        # CONFIRMED Ib + Ie MUST EQUAL 1 FOR DCHAIN
    f.close()

# Get list of nuclide identifies present in activity-to-dose file
if compare_activity_to_dose_lists:
    activity_coeff_nuclides = []
    f = open(activity_to_dose_lib_path)
    li = -1
    for line in f:
        li += 1
        if li <= 0: continue
        activity_coeff_nuclides.append(line[1:7])
    f.close()


# Get list of nuclide identifies present in decay data library file and if they decay via B+/EC.
# Also, collect info to form txt version of decay file because why not
decay_lib_nuclides = []

# Record 1 info
half_life = []
half_life_sec = []
Q_avg = []

# Record 3 info
num_decay_modes = [] # number of decay modes listed; this value is converted to an int
E_beta = []
E_gamma = []
E_alpha = []

# Record 4 info
decay_number = []
Q_value = []
branching_ratio = []
daughter = []

# Misc info
chg = []

decay_Bec_nuclides = []
all_decay_modes = [] # list of all unique decay modes


f = open(decay_data_DCHAIN_lib_path)
li = -1 # line index
lioi = 0 # line index of interest where nuclide record began
ii = -1 # isotope index
n_decays_left_to_log = 1 # counter for how many times code needs to hunt for decay info
searching_for_decay_info = False # more decay info exists to be extracted
for line in f:
    li += 1
    if line[0]=='%': # Record 1 : start of new nuclide
        ii += 1
        lioi = li # line index of interest where nuclide record began
        
        decay_lib_nuclides.append(line[2:8])
        half_life_sec.append(line[33:46])
        Q_avg.append(line[47:58])
        half_life.append(line[59:70])
        
        chg.append('      ')
        
        #print(decay_lib_nuclides[ii],half_life_sec[ii],Q_avg[ii],half_life[ii])
        #if ii == 20: sys.exit()
        
    if li == lioi + 2: # Record 3 : read info on decay
        num_decay_modes.append(int(line[:6]))
        E_beta.append(line[19:30])
        E_gamma.append(line[31:42])
        E_alpha.append(line[43:54])
        
        #print('\t',num_decay_modes[ii],E_beta[ii],E_gamma[ii],E_alpha[ii])
        #if ii == 20: sys.exit()
        
        if line[5] != '0': 
            searching_for_decay_info = True
            n_decays_left_to_log = num_decay_modes[ii]
        else: 
            searching_for_decay_info = False
        
        # advance arrays with empty sub-arrays; these will remain empty for stable isotopes
        decay_number.append([])
        Q_value.append([])
        branching_ratio.append([])
        daughter.append([])
            
    if searching_for_decay_info and li == lioi + 3 + (num_decay_modes[ii]-n_decays_left_to_log):
        decay_number[ii].append(line[:12])
        if line[:12] not in all_decay_modes: all_decay_modes.append(line[:12])
        Q_value[ii].append(line[13:24])
        branching_ratio[ii].append(line[25:36])
        daughter[ii].append(line[42:48])
        
        n_decays_left_to_log += -1
        if n_decays_left_to_log == 0:
            searching_for_decay_info = False
            
            #print('\t\t',decay_number[ii],Q_value[ii],branching_ratio[ii],daughter[ii])
            #if ii >= 50: sys.exit()
f.close()

print('All unique decay modes:',all_decay_modes)
#sys.exit()


# determine which B+/EC decaying isotopes are unique to each list\
if compare_EC_decays:
    print('Comparing new and reference EC libraries...     ({:0.2f} seconds elapsed)'.format(time.time()-start))
    
    EC_in_NEW_not_in_OLD = []
    EC_in_NEW_not_in_OLD_decay_nums = []
    EC_in_OLD_not_in_NEW = []
    n_EC_in_OLD = len(ec_lib_nuclides)
    n_EC_in_NEW = 0
    
    for i in range(len(decay_lib_nuclides)):
        if '        2.00' in decay_number[i] or '        2.40' in decay_number[i] or '        2.70' in decay_number[i] or '       27.70' in decay_number[i]:
            n_EC_in_NEW += 1
            if decay_lib_nuclides[i] not in ec_lib_nuclides:
                EC_in_NEW_not_in_OLD.append(decay_lib_nuclides[i])
                EC_in_NEW_not_in_OLD_decay_nums.append(decay_number)
    
    for i in range(len(ec_lib_nuclides)):
        if ec_lib_nuclides[i] not in decay_lib_nuclides:
            EC_in_OLD_not_in_NEW.append(ec_lib_nuclides[i])
        else:
            ii = find(ec_lib_nuclides[i],decay_lib_nuclides)
            if '        2.00' not in decay_number[ii] and '        2.40' not in decay_number[ii] and '        2.70' not in decay_number[ii] and '       27.70' not in decay_number[ii]:
                EC_in_OLD_not_in_NEW.append(ec_lib_nuclides[i])
    
    print('\n')
    print('B+/EC decays present in new list = {} and in reference list = {}'.format(str(n_EC_in_NEW),str(n_EC_in_OLD)))
    print(len(EC_in_NEW_not_in_OLD),'B+/EC decays present in new list that are absent from reference list:')
    print('\t',EC_in_NEW_not_in_OLD)
    print(len(EC_in_OLD_not_in_NEW),'B+/EC decays present in reference list that are absent from new list:')
    print('\t',EC_in_OLD_not_in_NEW)
    print('\n')



# determine which isotopes are unique to each list for activity-to-dose ratios
if compare_activity_to_dose_lists:
    print('Comparing new and reference isotope lists in activity-to-dose table...     ({:0.2f} seconds elapsed)'.format(time.time()-start))
    
    i_in_NEW_not_in_OLD = []
    i_in_OLD_not_in_NEW = []
    
    for i in range(len(decay_lib_nuclides)):
        if decay_lib_nuclides[i] not in activity_coeff_nuclides:
            i_in_NEW_not_in_OLD.append(decay_lib_nuclides[i])
            
    for i in range(len(activity_coeff_nuclides)):
        if activity_coeff_nuclides[i] not in decay_lib_nuclides:
            i_in_OLD_not_in_NEW.append(activity_coeff_nuclides[i])        
    
    print('\n')
    print('Isotopes present in new list = {} and in reference list = {}'.format(str(len(decay_lib_nuclides)),str(len(activity_coeff_nuclides))))
    print(len(i_in_NEW_not_in_OLD),'Isotopes present in new list that are absent from reference activity-to-dose list:')
    print('\t',i_in_NEW_not_in_OLD)
    print(len(i_in_OLD_not_in_NEW),'Isotopes present in reference activity-to-dose list that are absent from new list:')
    print('\t',i_in_OLD_not_in_NEW)
    print('\n')



# build decay data human-readable text file
print('Writing human-readable decay database text file...     ({:0.2f} seconds elapsed)'.format(time.time()-start))
decay_txt = 'nuclid    half-life       E-beta     E-gamma     E-alpha     decay   branching  d-nucl   chg' + '\n'

for i in range(len(decay_lib_nuclides)):
    
    if 'stable' in half_life[i]:
        decay_txt += ' ' + decay_lib_nuclides[i] + ' ' + half_life[i] + '\n'
        continue
    
    # Print Record 1 and 3 items
    decay_txt += ' ' + decay_lib_nuclides[i] + ' ' + half_life[i] + '   ' + '{:10.4E}'.format(float(E_beta[i])) + '  ' + '{:10.4E}'.format(float(E_gamma[i])) + '  ' + '{:10.4E}'.format(float(E_alpha[i])) + ' ...'
    
    for j in range(len(decay_number[i])):
        if j != 0: decay_txt += '                                                            '
        decay_txt += decay_number[i][j][-6:] + '  ' + '{:10.4E}'.format(float(branching_ratio[i][j])) + '  ' + daughter[i][j]  # + chg[i]
        if j == 0: decay_txt += chg[i]
        decay_txt += '\n'
        
# Save text file
f2 = open(base_projectdir_path+new_decay_lib_name+'_text',"w+")
f2.write(decay_txt)
f2.close() 



# Write new B+/EC library file
# If Q value is above 10 MeV, only B+ decay
# If Q value is below 1.022 MeV, only EC
# ENSDF data used where available, otherwise interpolated from linear relationship.


np.save(base_projectdir_path+'Dname_list_'+new_decay_lib_name+'.npy',decay_lib_nuclides)






print("\nDone.   ({:0.2f} seconds elapsed)".format(time.time()-start)) 