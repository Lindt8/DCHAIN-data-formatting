'''
Created on May 21, 2019

@author: Hunter
'''

'''
This code serves to compare the different methods used to compile the B+/EC ratio libraries.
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


old_ec_lib_fname = 'ORIGINAL_lib_ec'
new_ec_lib_fnames = ['ENSDF_ec_lib','JENDL_ec_lib-from_annihilation_gammas','JENDL_ec_lib-from_positron_events','ENDFB-VIII0_ec_lib-from_annihilation_gammas','ENDFB-VIII0_ec_lib-from_positron_events']

'''
# This includes ALL isotopes, not just EC/B+ ones, making its usage here not appropriate
desired_isotope_list_fname = 'NEW_decay_text' # list of parent isotopes that should be present in final lib to match ENDF decay file, for now just parse the human-readable decay_text file

f = open(base_projectdir_path+desired_isotope_list_fname)
desired_isotope_list = []
li = -1 # line index
for line in f:
    li += 1
    if li <= 0: continue # skip header line
    iso_dname = line[1:7]
    if iso_dname == '      ':
        continue
    else:
        desired_isotope_list.append(iso_dname)
'''    

def parse_EC_lib_file(ec_lib_text):
    '''
    Input text string from ec_lib file.
    Outputs 5 arrays/lists:
      - Dname - DCHAIN formatted name of parent isotope
      - I_Bp - Intensity of positron emission channel
      - I_EC - Intensity of electron capture channel (=1-I_Bp)
      - Dnote - 2-character note about data values
      - Q - average Q-value (in MeV) of the B+/EC decay 
    '''
    lines = ec_lib_text # ec_lib_text.split('\n')
    Dname, I_Bp, I_EC, Dnote, Q = [], [], [], [], []
    for line in lines:
        Dname.append(line[1:7])
        I_Bp.append(float(line[8:20].replace('          ','0.0'))) # really is 9:19 but with spaces on either side
        I_EC.append(float(line[20:32].replace('          ','0.0'))) # really is 21:31 but with spaces on either side
        Dnote.append(line[33:35])
        if len(line) > 40: # prevent issues from missing Q values like in original EC lib file
            Q.append(abs(float(line[38:]))) # use abs in case minus sign slips in
        else:
            Q.append(None)
    
    return Dname, I_Bp, I_EC, Dnote, Q

#mm_raw_text = np.empty((3,5,3,3,3,7,12), dtype='object')

old_ec_lib_vals = []
new_ec_lib_vals = [ [] , [] , [] , [] , [] ] # First index = ['ENSDF_ec_lib','JENDL_ec_lib-from_annihilation_gammas','JENDL_ec_lib-from_positron_events','ENDFB-VIII0_ec_lib-from_annihilation_gammas','ENDFB-VIII0_ec_lib-from_positron_events'] ; Second index = [Dname, I_Bp, I_EC, Dnote, Q]

ec_lib_txt_raw_lines = [] # OLD, ENSDF, JENDL-annh photons, JENDL-positrons, ENDF8-annh photons, ENDF8-positrons

f = open(base_projectdir_path+old_ec_lib_fname)
old_ec_lib_txt = f.readlines()
ec_lib_txt_raw_lines.append(old_ec_lib_txt)
f.close()
old_ec_lib_vals = parse_EC_lib_file(old_ec_lib_txt)

for i in range(len(new_ec_lib_fnames)):
    f = open(base_projectdir_path+new_ec_lib_fnames[i])
    new_ec_lib_txt = f.readlines()
    ec_lib_txt_raw_lines.append(new_ec_lib_txt)
    new_ec_lib_vals[i] = parse_EC_lib_file(new_ec_lib_txt)

# This sets the list of isotopes to be compared against (baseline set)
desired_isotope_list = new_ec_lib_vals[3][0]

# Determine which isotopes, of the ones desired, are present in each file
indices_of_desired_isotopes_in_new_list = [ [], [], [], [], [], [] ] # -1 if absent otherwise equal to index in source list; OLD, ENSDF, JENDL-annh photons, JENDL-positrons, ENDF-annh photons, ENDF-positrons

for i in range(len(indices_of_desired_isotopes_in_new_list)):
    if i==0: 
        ec_lib_vals = old_ec_lib_vals
    else:
        ec_lib_vals = new_ec_lib_vals[i-1]
        
    for j in range(len(desired_isotope_list)):
        desired_isotope_name = desired_isotope_list[j]
        if desired_isotope_name in ec_lib_vals[0]:
            iso_index = find(desired_isotope_name,ec_lib_vals[0])
            indices_of_desired_isotopes_in_new_list[i].append(iso_index)
        else:
            indices_of_desired_isotopes_in_new_list[i].append(-1)
            


# Generate tab-delimited table for studying differences (ultimately to be pasted into Excel with cell highlighting?)
tab_text = ''
EC_lib_short_names = ['OLD','ENSDF','JENDL-511','JENDL-B+','ENDF8-511','ENDF8-B+']

# Generate header lines
tab_h1 = ' \t Isotope in lib?\t'
for i in range(len(EC_lib_short_names)):
    tab_h1 += '\t'
tab_h1 += 'I_Bp values (%)\t'
for i in range(len(EC_lib_short_names)):
    tab_h1 += '\t'
tab_h1 += 'I_EC values (%)\t'
for i in range(len(EC_lib_short_names)):
    tab_h1 += '\t'
tab_h1 += 'Q-values (MeV)\t'
for i in range(len(EC_lib_short_names)):
    tab_h1 += '\t'

tab_h2 = 'Isotope\t'
for i in range(len(EC_lib_short_names)):
    tab_h2 += '{}\t'.format(EC_lib_short_names[i])
tab_h2 += '\t'
for i in range(len(EC_lib_short_names)):
    tab_h2 += '{}\t'.format(EC_lib_short_names[i])
tab_h2 += '\t'
for i in range(len(EC_lib_short_names)):
    tab_h2 += '{}\t'.format(EC_lib_short_names[i])
tab_h2 += '\t'
for i in range(len(EC_lib_short_names)):
    tab_h2 += '{}\t'.format(EC_lib_short_names[i])
tab_h2 += '\t'
    
tab_text += tab_h1 + '\n' + tab_h2 + '\n'

for i in range(len(desired_isotope_list)):
    line_text = '{}\t'.format(desired_isotope_list[i])
    
    # Denote presence of each isotope in each library
    for j in range(len(EC_lib_short_names)):
        isoi = indices_of_desired_isotopes_in_new_list[j][i]
        if isoi != -1:
            val = 1
        else:
            val = 0
        line_text += '{}\t'.format(val)
    line_text += '\t'
    
    # Get "OLD" numeric values
    isoi_old = indices_of_desired_isotopes_in_new_list[0][i]
    if isoi_old == -1:
        I_Bp_old = 0
        I_EC_old = 0
        Q_old = 0
    else:
        I_Bp_old = old_ec_lib_vals[1][isoi_old]
        I_EC_old = old_ec_lib_vals[2][isoi_old]
        Q_old = old_ec_lib_vals[4][isoi_old]
    
    
    # Get "NEW" numeric values
    I_Bp_new = []
    I_EC_new = []
    Q_new = []
    for j in range(len(EC_lib_short_names)-1):
        isoi_new = indices_of_desired_isotopes_in_new_list[j+1][i]
        if isoi_new == -1:
            I_Bp_new.append(0)
            I_EC_new.append(0)
            Q_new.append(0)
        else:
            I_Bp_new.append(new_ec_lib_vals[j][1][isoi_new])
            I_EC_new.append(new_ec_lib_vals[j][2][isoi_new])
            Q_new.append(new_ec_lib_vals[j][4][isoi_new])    
        
    # Positron intensities
    line_text += '{:8.6g}\t'.format(I_Bp_old)
    for j in range(len(EC_lib_short_names)-1):
        line_text += '{:8.4E}\t'.format(I_Bp_new[j])
    line_text += '\t'
    
    # EC intensities
    line_text += '{:8.6g}\t'.format(I_EC_old)
    for j in range(len(EC_lib_short_names)-1):
        line_text += '{:8.4E}\t'.format(I_EC_new[j])
    line_text += '\t'
    
    # Q values
    if Q_old == None:
        line_text += '{}\t'.format('        ')
    else:
        line_text += '{:8.4E}\t'.format(Q_old)
    for j in range(len(EC_lib_short_names)-1):
        line_text += '{:8.4E}\t'.format(Q_new[j])
    line_text += '\t'
    
    '''
    # Display difference in I_Bp for OLD - NEW
    for j in range(len(EC_lib_short_names)-1):
        line_text += '{:8.4E}\t'.format(I_Bp_old-I_Bp_new[j])
    line_text += '\t'
    
    # Display percent difference in Q for OLD - NEW
    for j in range(len(EC_lib_short_names)-1):
        if Q_old == None and Q_new[j] == 0:
            pct_diff_frac = 0.0
        elif Q_old == None or Q_new[j] == 0:
            pct_diff_frac = 1.0
        else:
            pct_diff_frac = abs(Q_old - Q_new[j])/(0.5*(Q_old + Q_new[j]))
        line_text += '{:8.4E}\t'.format(pct_diff_frac)
    line_text += '\t'
    '''
    
    tab_text += line_text + '\n'
#print(tab_text)

# Save text file
f2 = open(base_projectdir_path+r'EC_lib_diagnostic_table.txt',"w+")
f2.write(tab_text)
f2.close() 



'''
Now assemble actual EC/B+ file to be used by DCHAIN.

While the files generated from the ENDF-formatted data library of interest will have
information on all of the isotopes in that library, my experience has shown that the 
data derived from those files is often less accurate than data taken straight from 
ENSDF files, though identifying isomers specified in an ENDF library in the ENSDF 
files can be quite tricky.  So, to get the best of both worlds, this code seeks to 
just assemble a hybrid EC_lib file using whatever information is available but
giving preference to whichever base libraries the user desires.
'''

ectxt = ''
ectxt_commented = ''

EC_lib_5char_names = ['OLD  ','ENSDF','J-511','J-B+ ','E-511','E-B+ ']
dataset_priorities = [5,1,3,0,4,2] # ranking preference of dataset used: 0=OLD, 1=ENSDF, 2=JENDL-annh photons, 3=JENDL-positrons, 4=ENDF8-annh photons, 5=ENDF8-positrons

for i in range(len(desired_isotope_list)):
    Dname = desired_isotope_list[i]
    
    present = []
    # Denote presence of each isotope in each library
    for j in range(len(EC_lib_short_names)):
        isoi = indices_of_desired_isotopes_in_new_list[j][i]
        if isoi != -1:
            present.append(True)
        else:
            present.append(False)
    
    # Get values
    I_Bp = []
    I_EC = []
    Dnote = []
    Q = []
    
    isoi_old = indices_of_desired_isotopes_in_new_list[0][i]
    if isoi_old == -1:
        I_Bp.append(None)
        I_EC.append(None)
        Dnote.append(None)
        Q.append(None)
    else:
        I_Bp.append(old_ec_lib_vals[1][isoi_old])
        I_EC.append(old_ec_lib_vals[2][isoi_old])
        Dnote.append(old_ec_lib_vals[3][isoi_old])
        Q.append(old_ec_lib_vals[4][isoi_old])
    
    for j in range(len(EC_lib_short_names)-1):
        isoi_new = indices_of_desired_isotopes_in_new_list[j+1][i]
        if isoi_new == -1:
            I_Bp.append(None)
            I_EC.append(None)
            Dnote.append(None)
            Q.append(None)
        else:
            I_Bp.append(new_ec_lib_vals[j][1][isoi_new])
            I_EC.append(new_ec_lib_vals[j][2][isoi_new])
            Dnote.append(new_ec_lib_vals[j][3][isoi_new])
            Q.append(new_ec_lib_vals[j][4][isoi_new])    
            
            
    
    # Now, decide on which data set to use
    prefer_noncalculated_values = True
    dataset_selected_yet = False
    
    if prefer_noncalculated_values:
        for pi in dataset_priorities:
            if (present[pi]) and (not dataset_selected_yet) and ('ci' not in Dnote[pi]) and ('?' not in Dnote[pi]) and ('%' not in Dnote[pi]): # Isotope exists in library and is NOT a "calculated" value
                isoi = indices_of_desired_isotopes_in_new_list[pi][i]
                
                ectxt += ec_lib_txt_raw_lines[pi][isoi]
                ectxt_commented += EC_lib_5char_names[pi] + '  ' + ec_lib_txt_raw_lines[pi][isoi]
                
                dataset_selected_yet = True # commenting this line out yields a hybrid file with duplicate entries where possible, interesting for studying differences in datasets
    
    for pi in dataset_priorities:
        if present[pi] and not dataset_selected_yet: # Isotope exists in library
            isoi = indices_of_desired_isotopes_in_new_list[pi][i]
            
            ectxt += ec_lib_txt_raw_lines[pi][isoi]
            ectxt_commented += EC_lib_5char_names[pi] + '  ' + ec_lib_txt_raw_lines[pi][isoi]
            
            dataset_selected_yet = True # commenting this line out yields a hybrid file with duplicate entries where possible, interesting for studying differences in datasets

f3 = open(base_projectdir_path+r'HYBRID_ENDF_ec_lib',"w+")
f3.write(ectxt)
f3.close() 

f4 = open(base_projectdir_path+r'HYBRID_ec_lib_with_source_set_column_v2',"w+")
f4.write(ectxt_commented)
f4.close() 









print("\nDone.   ({:0.2f} seconds elapsed)".format(time.time()-start)) 

