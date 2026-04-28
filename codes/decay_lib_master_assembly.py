'''
Created on Jun 6, 2019

@author: Hunter
'''
'''
Before this script, assembly of the final decay library files for DCHAIN was rather clunky, 
involving running numerous scripts and tweaking settings in them.  This script seeks to 
generalize and consolidate this whole process into a single code.

Due to the peculiarities of Matsuda-san's script for parsing ENDF files to generate 
DCHAIN-formatted decay libraries, that process will be left alone.  Thus, prior to using this 
script, one should already have one (or more) DCHAIN-formatted decay libraries prepared.

Additionally, since the assembly of electron capture / positron emission ratios is complex 
due to data source formatting differences (ENDF vs ENSDF) and methodology differences
(for ENDF, counting B+ emissions versus 511 keV annihilation emissions), this code will not
serve the purpose of generating the initial EC ratio libraries.  Prior to using this code, 
one should already have one (or more) DCHAIN-formatted electron capture ratio libraries prepared.

This code's broad purpose is to consolidate the decay information from multiple sources.  Some
isotopes or data are exclusive to specific libraries; there seems to be no "universal" library
out there with all of the information (though ENDF/B-VIII.0 comes close).  Thus, this code allows
for mixing and matching from different sources to generate a final file missing as few nuclides 
as possible.  The user can select which decay libraries can be considered and how they should 
be prioritized (i.e. ENDF over JENDL or ENDF over the original DCHAIN library).

After compiling the decay library, it will automatically generate the human-readable text 
version of the decay library and the dose rate coefficient data file.  

Then, the user can select how the electron capture libraries should be merged, giving conditions 
for the prioritization of each library.
'''

import numpy as np
import os
import sys
import matplotlib.pyplot as plt
import time
import re
from mendeleev import element
import bisect

def find(target, myList):
    for i in range(len(myList)):
        if myList[i] == target:
            return i

def Dname_to_ZAM(Dname):
    '''
    Converts a DCHAIN-formatted nuclide name to a ZZZAAAM number
    '''
    elms = ["XX",\
            "H ","He","Li","Be","B ","C ","N ","O ","F ","Ne",\
            "Na","Mg","Al","Si","P ","S ","Cl","Ar","K ","Ca",\
            "Sc","Ti","V ","Cr","Mn","Fe","Co","Ni","Cu","Zn",\
            "Ga","Ge","As","Se","Br","Kr","Rb","Sr","Y ","Zr",\
            "Nb","Mo","Tc","Ru","Rh","Pd","Ag","Cd","In","Sn",\
            "Sb","Te","I ","Xe","Cs","Ba","La","Ce","Pr","Nd",\
            "Pm","Sm","Eu","Gd","Tb","Dy","Ho","Er","Tm","Yb",\
            "Lu","Hf","Ta","W ","Re","Os","Ir","Pt","Au","Hg",\
            "Tl","Pb","Bi","Po","At","Rn","Fr","Ra","Ac","Th",\
            "Pa","U ","Np","Pu","Am","Cm","Bk","Cf","Es","Fm",\
            "Md","No","Lr","Rf","Db","Sg","Bh","Hs","Mt","Ds",\
            "Rg"]
    AAA = Dname[2:5]
    A = int(AAA)
    Z = find(Dname[0:2],elms)
    #symbol = Dname[0:2].strip()
    #Z = element(symbol).atomic_number
    if Dname[-1] == ' ':
        m = 0
    elif Dname[-1] == 'm':
        m = 1
    elif Dname[-1] == 'n':
        m = 2
    elif Dname[-1] == 'O':
        m = 3
    ZAM = int(10000*Z + 10*A + m)
    return ZAM

def time_str_to_sec_multiplier(time_str):
    '''
    Provide a time unit and this function provides what those time units need to be
    multiplied by to obtain seconds.
    '''
    if time_str == 's':
        m = 1
    elif time_str == 'm':
        m = 60
    elif time_str == 'h':
        m = 60*60
    elif time_str == 'd':
        m = 60*60*24
    elif time_str == 'y':
        m = 60*60*24*365.25
    elif time_str == 'ms':
        m = 1e-3
    elif time_str == 'us':
        m = 1e-6
    return m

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


# Timer start
start = time.time()



'''
*********************************************************************
                    USER CONTROLLED PARAMETERS
*********************************************************************
'''
# Folder containing all other relevant paths to this script
base_local_path = r"C:\work\\"
base_projectdir_path = base_local_path + r"JAEA_postdoc\Induced_Activity_Project\DCHAIN_data_formatting\\"
data_file_folder = base_projectdir_path + r"DCHAIN_data_files\\"

# Descriptive label for this compillation
compillation_name = 'Composite-'
all_nuclide_name = compillation_name + 'EJO'
ec_nuclide_name  = compillation_name + 'ESJO'

# Names of decay library files
decay_lib_filenames = ['ORIGINAL_spd-dcylib', 'jendlddf2015-pure', 'ENDF-B-VIIIp0_decay']
decay_lib_nicknames = ['Old-DCHAIN-lib','JENDL/DDF-2015','ENDF/B-VIII.0 ']
considered_decay_lib_indices = [2,1,0] # list, in prioritized order, which decay libs to merge. ENDF > JENDL > Original (EJO)
#considered_decay_lib_indices = [1,2,0] # list, in prioritized order, which decay libs to merge. ENDF > JENDL > Original (JEO)

new_decay_lib_filename = data_file_folder + all_nuclide_name + '_spd-dcylib'
new_decay_lib_human_readable_version_filename = data_file_folder + all_nuclide_name + '_spd-dcytxt'
new_dose_rate_coeff_lib_filename = data_file_folder + all_nuclide_name + '_dose_rate_coeff.dat'

# Names of electron capture / positron emission ratio library files
ec_lib_filenames = ['ORIGINAL_lib_ec','ENSDF_ec_lib','JENDL_ec_lib-from_positron_events','JENDL_ec_lib-from_annihilation_gammas','ENDFB-VIII0_ec_lib-from_positron_events','ENDFB-VIII0_ec_lib-from_annihilation_gammas']
ec_lib_nicknames = ['Old-DCHAIN-lib','ENSDF (2019-01-01)','JENDL/DDF-2015 (B+)','JENDL/DDF-2015 (511keV g)','ENDF/B-VIII.0 (B+)','ENDF/B-VIII.0 (511keV g)']
considered_ec_lib_indices = [4,1,2,0] # list, in prioritized order, which EC libs to merge. ENDF(B+) > ENSDF > JENDL(B+) > Original (ESJO)
#considered_ec_lib_indices = [2,1,4,0] # list, in prioritized order, which EC libs to merge. JENDL(B+) > ENSDF > ENDF(B+) > Original (JSEO)
#considered_ec_lib_indices = [1,4,2,0] # list, in prioritized order, which EC libs to merge. ENSDF > ENDF(B+) > JENDL(B+) > Original (SEJO)
#considered_ec_lib_indices = [1,2,4,0] # list, in prioritized order, which EC libs to merge. ENSDF > JENDL(B+) > ENDF(B+) > Original (SJEO)

new_ec_lib_filename = data_file_folder + ec_nuclide_name + '_lib_ec'
new_ec_lib_with_sources_filename = data_file_folder + ec_nuclide_name + '_lib_ec_with_sources'

prefer_noncalculated_values = True  # some libraries include automatically calculated values when ratio data is otherwise missing; this opts to prioritize ANY library with listed values over calculated ones


'''
*********************************************************************
                 END OF USER CONTROLLED PARAMETERS
*********************************************************************
'''

print('{:<50}     ({:0.2f} seconds elapsed)'.format('Parsing decay library files...',time.time()-start))


# Initialize lists for storing information
decay_lib_nuclides = []
decay_lib_nuclides_ZZZAAAM = []
nuclide_whole_entries = []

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

for dli in range(len(decay_lib_filenames)):
    decay_lib_nuclides.append([])
    decay_lib_nuclides_ZZZAAAM.append([])
    nuclide_whole_entries.append([])
    # Record 1 info
    half_life.append([])
    half_life_sec.append([])
    Q_avg.append([])
    # Record 3 info
    num_decay_modes.append([]) # number of decay modes listed; this value is converted to an int
    E_beta.append([])
    E_gamma.append([])
    E_alpha.append([])
    # Record 4 info
    decay_number.append([])
    Q_value.append([])
    branching_ratio.append([])
    daughter.append([])
    # Misc info
    chg.append([])


# Parse decay libraries
for dli in considered_decay_lib_indices:
    
    decay_data_DCHAIN_lib_path = data_file_folder + decay_lib_filenames[dli]
    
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
            nuclide_whole_entries[dli].append(line)
            
            decay_lib_nuclides[dli].append(line[2:8])
            decay_lib_nuclides_ZZZAAAM[dli].append(Dname_to_ZAM(line[2:8]))
            half_life_sec[dli].append(line[33:46])
            Q_avg[dli].append(line[47:58])
            half_life[dli].append(line[59:70])
            
            chg[dli].append('      ')
            
            #print(decay_lib_nuclides[ii],half_life_sec[ii],Q_avg[ii],half_life[ii])
            #if ii == 20: sys.exit()
        else:
            nuclide_whole_entries[dli][ii] += (line)
        
        #if li == lioi + 1: # Record 2 : reference data
        #    nuclide_whole_entries[dli][ii] += (line)
        
        if li == lioi + 2: # Record 3 : read info on decay
            #nuclide_whole_entries[dli][ii] += (line)
            num_decay_modes[dli].append(int(line[:6]))
            E_beta[dli].append(line[19:30])
            E_gamma[dli].append(line[31:42])
            E_alpha[dli].append(line[43:54])
            
            #print('\t',num_decay_modes[ii],E_beta[ii],E_gamma[ii],E_alpha[ii])
            #if ii == 20: sys.exit()
            
            if line[5] != '0': 
                searching_for_decay_info = True
                n_decays_left_to_log = num_decay_modes[dli][ii]
            else: 
                searching_for_decay_info = False
            
            # advance arrays with empty sub-arrays; these will remain empty for stable isotopes
            decay_number[dli].append([])
            Q_value[dli].append([])
            branching_ratio[dli].append([])
            daughter[dli].append([])
                
        if searching_for_decay_info and li == lioi + 3 + (num_decay_modes[dli][ii]-n_decays_left_to_log):
            #nuclide_whole_entries[dli][ii] += (line)
            decay_number[dli][ii].append(line[:12])
            Q_value[dli][ii].append(line[13:24])
            branching_ratio[dli][ii].append(line[25:36])
            daughter[dli][ii].append(line[42:48])
            
            n_decays_left_to_log += -1
            if n_decays_left_to_log == 0:
                searching_for_decay_info = False
                
                #print('\t\t',decay_number[ii],Q_value[ii],branching_ratio[ii],daughter[ii])
                #if ii >= 50: sys.exit()
    f.close()
    
    print('\t{} - {} nuclides found'.format(decay_lib_filenames[dli],len(decay_lib_nuclides[dli])))



print('{:<50}     ({:0.2f} seconds elapsed)'.format('Assembling master decay library file...',time.time()-start))

# First, assemble a list of all nuclides present, in order of increasing ZZZAAAM
nuclides_list = []
ZZZAAAM_list = []
libs_with_nuclide = []
original_lib_nuclide_indices = []
decay_lib_entries = []
#print(len(decay_lib_nuclides[0]),len(decay_lib_nuclides[1]),len(decay_lib_nuclides[2]))

for dli in considered_decay_lib_indices: # decay library index
    for ni in range(len(decay_lib_nuclides[dli])): # nuclide index within individual library
        Dname = decay_lib_nuclides[dli][ni]
        ZZZAAAM = decay_lib_nuclides_ZZZAAAM[dli][ni]
        #print(Dname,ZZZAAAM)
        if ZZZAAAM not in ZZZAAAM_list:
            bisect.insort_left(ZZZAAAM_list, ZZZAAAM)
            zami = ZZZAAAM_list.index(ZZZAAAM)
            nuclides_list.insert(zami,Dname)
            libs_with_nuclide.insert(zami,[dli])
            original_lib_nuclide_indices.insert(zami,[ni])
            decay_lib_entries.insert(zami,[nuclide_whole_entries[dli][ni]])
        else: # already in list
            zami = ZZZAAAM_list.index(ZZZAAAM)
            libs_with_nuclide[zami].append(dli)
            original_lib_nuclide_indices[zami].append(ni)
            decay_lib_entries[zami].append(nuclide_whole_entries[dli][ni])

new_decay_lib_text = ''
for ni in range(len(nuclides_list)):
    libi = libs_with_nuclide[ni][0] # library index, since nuclides were sorted in preferred order, it should simply mean looking up the first time the nuclide was logged
    new_decay_lib_text += decay_lib_entries[ni][0]

# save file
#new_decay_lib_path = data_file_folder + new_decay_lib_filename
f1 = open(new_decay_lib_filename,"w+")
f1.write(new_decay_lib_text)
f1.close() 

print('\tA total of {} unique nuclides were found across the {} selected decay libraries.'.format(str(len(nuclides_list)),str(len(considered_decay_lib_indices))))

# Figure out how many nuclides are unique to each library
n_common_to_all = 0
n_unique_nuclides_per_lib = []
for i in range(len(decay_lib_filenames)):
    n_unique_nuclides_per_lib.append(0)
for ni in range(len(nuclides_list)):
    if len(libs_with_nuclide[ni]) == len(considered_decay_lib_indices):
        n_common_to_all += 1
    elif len(libs_with_nuclide[ni]) == 1:
        n_unique_nuclides_per_lib[libs_with_nuclide[ni][0]] += 1

print('\t\t{} common to all {} libraries'.format(str(n_common_to_all),str(len(considered_decay_lib_indices))))
for dli in considered_decay_lib_indices:
    print('\t\t{} unique to {}'.format(n_unique_nuclides_per_lib[dli],decay_lib_nicknames[dli]))
    


print('{:<50}     ({:0.2f} seconds elapsed)'.format('Assembling human-readable decay lib text file...',time.time()-start))

decay_txt = 'nuclid    half-life       E-beta     E-gamma     E-alpha     decay   branching  d-nucl   chg  Source' + '\n'

for ni in range(len(nuclides_list)):
    dli = libs_with_nuclide[ni][0] # library index, since nuclides were sorted in preferred order, it should simply mean looking up the first time the nuclide was logged
    ii = original_lib_nuclide_indices[ni][0] # isotope index in original library
    
    if 'stable' in half_life[dli][ii]:
        decay_txt += ' ' + nuclides_list[ni] + ' ' + half_life[dli][ii] + '\n'
        continue
    
    # Print Record 1 and 3 items
    decay_txt += ' ' + nuclides_list[ni] + ' ' + half_life[dli][ii] + '   ' + '{:10.4E}'.format(float(E_beta[dli][ii])) + '  ' + '{:10.4E}'.format(float(E_gamma[dli][ii])) + '  ' + '{:10.4E}'.format(float(E_alpha[dli][ii])) + ' ...'
    
    for j in range(len(decay_number[dli][ii])):
        if j != 0: decay_txt += '                                                            '
        decay_txt += decay_number[dli][ii][j][-6:] + '  ' + '{:10.4E}'.format(float(branching_ratio[dli][ii][j])) + '  ' + daughter[dli][ii][j]  # + chg[i]
        if j == 0: decay_txt += chg[dli][ii] + '  ' + decay_lib_nicknames[dli]
        decay_txt += '\n'

# save file
#new_decay_txt_path = data_file_folder + new_decay_lib_human_readable_version_filename
f2 = open(new_decay_lib_human_readable_version_filename,"w+")
f2.write(decay_txt)
f2.close() 


print('{:<50}     ({:0.2f} seconds elapsed)'.format('Assembling dose rate coefficient data file...',time.time()-start))

# UPDATE THIS METHOD LATER?
original_dose_coeff_path = data_file_folder + 'ORIGINAL_dose_rate_coeff.dat'
f = open(original_dose_coeff_path)
dose_lines = f.readlines()
f.close()
dose_lines_header = dose_lines[0]
dose_lines = dose_lines[1:]

dose_names = []
for i in range(len(dose_lines)):
    dose_names.append(dose_lines[i][1:7])

dose_new_str = dose_lines_header
for i in range(len(nuclides_list)):
    if nuclides_list[i] in dose_names:
        di = find(nuclides_list[i], dose_names)
        dose_new_str += dose_lines[di]
    else:
        dose_new_str += ' {}    {}\n'.format(nuclides_list[i],'0.0000E+00')

# In python string logic, note that ' '<'m' and 'm'<'n' both return True
#new_dose_coeff_path = data_file_folder + new_dose_rate_coeff_lib_filename
f3 = open(new_dose_rate_coeff_lib_filename,"w+")
f3.write(dose_new_str)
f3.close() 



print('{:<50}     ({:0.2f} seconds elapsed)'.format('Parsing electron capture ratio libraries...',time.time()-start))

# Read EC lib files
ec_lib_vals = [] # First index = ['ENSDF_ec_lib','JENDL_ec_lib-from_annihilation_gammas','JENDL_ec_lib-from_positron_events','ENDFB-VIII0_ec_lib-from_annihilation_gammas','ENDFB-VIII0_ec_lib-from_positron_events'] ; Second index = [Dname, I_Bp, I_EC, Dnote, Q]
ec_lib_txt_raw_lines = [] # OLD, ENSDF, JENDL-annh photons, JENDL-positrons, ENDF8-annh photons, ENDF8-positrons
indices_of_desired_isotopes_in_new_list = []
for i in range(len(ec_lib_filenames)):
    ec_lib_vals.append([])
    ec_lib_txt_raw_lines.append([])
    indices_of_desired_isotopes_in_new_list.append([])

for ecli in considered_ec_lib_indices:
    f = open(data_file_folder+ec_lib_filenames[ecli])
    new_ec_lib_txt = f.readlines()
    f.close()
    ec_lib_txt_raw_lines[ecli] = new_ec_lib_txt
    ec_lib_vals[ecli] = parse_EC_lib_file(new_ec_lib_txt)

# This sets the list of isotopes to be compared against (baseline set)
desired_isotope_list = nuclides_list

# Determine which isotopes, of the ones desired, are present in each file
for ecli in considered_ec_lib_indices:
    for j in range(len(desired_isotope_list)):
        desired_isotope_name = desired_isotope_list[j]
        if desired_isotope_name in ec_lib_vals[ecli][0]:
            iso_index = find(desired_isotope_name,ec_lib_vals[ecli][0])
            indices_of_desired_isotopes_in_new_list[ecli].append(iso_index)
        else:
            indices_of_desired_isotopes_in_new_list[ecli].append(-1)
            

print('{:<50}     ({:0.2f} seconds elapsed)'.format('Assembling master EC ratio library file...',time.time()-start))

ectxt = ''
ectxt_commented = ''

for ni in range(len(desired_isotope_list)):
    Dname = desired_isotope_list[ni]
    
    present = []
    for i in range(len(ec_lib_filenames)):
        present.append(False)
    # Denote presence of each isotope in each library
    for ecli in considered_ec_lib_indices:
        isoi = indices_of_desired_isotopes_in_new_list[ecli][ni]
        if isoi != -1:
            present[ecli] = (True)
        else:
            present[ecli] = (False)
    
    # Get values
    I_Bp = []
    I_EC = []
    Dnote = []
    Q = []
    for i in range(len(ec_lib_filenames)):
        I_Bp.append(None)
        I_EC.append(None)
        Dnote.append(None)
        Q.append(None)
    
    for ecli in considered_ec_lib_indices:
        isoi_new = indices_of_desired_isotopes_in_new_list[ecli][ni]
        if isoi_new == -1:
            I_Bp[ecli] = (None)
            I_EC[ecli] = (None)
            Dnote[ecli] = (None)
            Q[ecli] = (None)
        else:
            I_Bp[ecli] = (ec_lib_vals[ecli][1][isoi_new])
            I_EC[ecli] = (ec_lib_vals[ecli][2][isoi_new])
            Dnote[ecli] = (ec_lib_vals[ecli][3][isoi_new])
            Q[ecli] = (ec_lib_vals[ecli][4][isoi_new])    
            
    # Now, decide on which data set to use
    dataset_selected_yet = False
    
    if prefer_noncalculated_values:
        for pi in considered_ec_lib_indices:
            if (present[pi]) and (not dataset_selected_yet) and ('ci' not in Dnote[pi]) and ('?' not in Dnote[pi]) and ('%' not in Dnote[pi]): # Isotope exists in library and is NOT a "calculated" value
                isoi = indices_of_desired_isotopes_in_new_list[pi][ni]
                
                ectxt += ec_lib_txt_raw_lines[pi][isoi]
                
                if '%%' in ec_lib_txt_raw_lines[pi][isoi]:
                    ectxt_commented += ec_lib_txt_raw_lines[pi][isoi].replace('\n','') + '               ' + ec_lib_nicknames[pi] + '\n'
                else:
                    ectxt_commented += ec_lib_txt_raw_lines[pi][isoi].replace('\n','') + '  ' + ec_lib_nicknames[pi] + '\n'
                
                dataset_selected_yet = True # commenting this line out yields a hybrid file with duplicate entries where possible, interesting for studying differences in datasets
    
    for pi in considered_ec_lib_indices:
        if present[pi] and not dataset_selected_yet: # Isotope exists in library
            isoi = indices_of_desired_isotopes_in_new_list[pi][ni]
            
            ectxt += ec_lib_txt_raw_lines[pi][isoi]
            
            if '%%' in ec_lib_txt_raw_lines[pi][isoi]:
                ectxt_commented += ec_lib_txt_raw_lines[pi][isoi].replace('\n','') + '               ' + ec_lib_nicknames[pi] + '\n'
            else:
                ectxt_commented += ec_lib_txt_raw_lines[pi][isoi].replace('\n','') + '  ' + ec_lib_nicknames[pi] + '\n'
                
            dataset_selected_yet = True # commenting this line out yields a hybrid file with duplicate entries where possible, interesting for studying differences in datasets

# save files
f4 = open(new_ec_lib_filename,"w+")
f4.write(ectxt)
f4.close() 

f5 = open(new_ec_lib_with_sources_filename,"w+")
f5.write(ectxt_commented)
f5.close() 


print("\nDone.   ({:0.2f} seconds elapsed)".format(time.time()-start)) 