'''
Created on Apr 24, 2019

@author: Hunter
'''

'''
The purpose of this script is to check which files, if any, 
are missing from the final DCHAIN library folder after having
been converted from ENDF
'''

import numpy as np
import os
import sys
import matplotlib.pyplot as plt
import time
import re
from pathlib import Path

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

def Element_Sym_to_Z(sym):
    '''
    Description:
        Returns atomic number Z for a provided elemental symbol        
    
    Dependencies:
        find (function within the "Hunter's tools" package)
    
    Inputs:
        sym = string of elemental symbol for element of atomic number Z
    
    Outputs:
        Z = atomic number 
    '''
    elms = ["n ",\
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
            "Rg","Cn","Nh","Fl","Mc","Lv","Ts","Og"]
    
    if len(sym.strip())>2:
        print('Please provide a valid elemental symbol (1 or 2 characters), {} is too long'.format(sym))
        return -1
    
    # handle exception for neutron first
    if sym.strip()=='XX':
        return 0
    
    # make sure string is formatted to match entries in elms list
    sym2 = sym.strip()
    if len(sym2)==1: sym2 += ' '
    sym2 = sym2[0].upper() + sym2[1].lower()
    
    Z = find(sym2,elms)
    
    if Z==None:
        print('Z could not be found for element "{}"; please make sure entry is correct.'.format(sym))
        return -1
    
    return Z

# Timer start
start = time.time()

# Determine username on C drive for Dropbox folders
username = "admin"
base_user_path = r"C:\Users\\" + username + r'\\'
if not os.path.isdir(base_user_path):
    username = "Hunter"
    
# Folder containing all other relevant paths to this script
base_local_path = r"C:\work\\"
base_projectdir_path = base_local_path + r"JAEA_postdoc\Induced_Activity_Project\DCHAIN_data_formatting\ENDF-to-DCHAIN_xs_library_conversion\\"


#                   0             1               2             3            4          5            6           7             8          9
lib_names = ['ENDF/B-VIII.0','ENDF/B-VII.1','JENDL/AD-2017','JENDL-4.0','EAF-2010','FENDL/A-3.0','JEFF-3.3','TENDL-2017','BROND-3.1','CENDL-3.1']
lib_folder_names = ['ENDF-B-VIIIp0_neutrons','ENDF-B-VIIp1_neutrons','jendl-ad2017_0K_fixed','jendl40-or-up-0k_20160106','EAF-2010-709g','FENDL-A-3p0','JEFF-3p3','TENDL-2017_nxs','BROND-3p1','CENDL-3p1']
lib_informal_name = ['ENDF80','ENDF71','JENDLAD17','JENDL40','EAF10','FENDLA30','JEFF33','TENDL17','BROND31','CENDL31']
lib_dchain_names = ['ENDF-B-8-0','ENDF-B-7-1','JENDL-AD17','JENDL-4-0-','EAF-2010--','FENDL-A-30','JEFF-3-3--','TENDL-2017','BROND-3-1-','CENDL-3-1-']

lib_index = 3


lib_name = lib_names[lib_index]
ENDF_lib_path   = base_projectdir_path + r"ENDF-formatted_libraries\\" + lib_folder_names[lib_index] + r'\\'
DCHAIN_lib_path = base_projectdir_path + r"DCHAIN-formatted_libraries\\" + lib_folder_names[lib_index] + r'\\'
DCHAIN_final_lib_name = lib_dchain_names[lib_index]

DCHAIN_base_lib_path = base_projectdir_path + r"DCHAIN-formatted_libraries\\"

if 'TENDL' in lib_name: # TENDL stored in a separate location due to being so large
    ENDF_lib_path = r'C:\Nuclear_Data_Libraries\\' + lib_folder_names[lib_index]

ENDF_lib_informal_name = lib_informal_name[lib_index]


# User specified path for source ENDF folder of files, destination of DCHAIN files, and directory of PREPRO files
#ENDF_lib_path   = base_projectdir_path + r"ENDF-formatted_libraries\jendl-ad2017_0K_fixed\\"
#DCHAIN_lib_path = base_projectdir_path + r"DCHAIN-formatted_libraries\jendl-ad2017_0K_fixed\\"
#ENDF_lib_path   = base_projectdir_path + r"ENDF-formatted_libraries\ENDF-B-VIIIp0_neutrons\\"
#DCHAIN_lib_path = base_projectdir_path + r"DCHAIN-formatted_libraries\ENDF-B-VIIIp0_neutrons\\"
# Directory where files are temporarily moved to for the translation process
PREPRO_action_dir_path = base_projectdir_path + r"action_zone\\"


f1 = Path(ENDF_lib_path).rglob('*.*')
ENDF_files_list = [os.path.basename(str(x)) for x in f1]
f2 = Path(DCHAIN_lib_path).rglob('*.*')
DCHAIN_files_list = [os.path.basename(str(x)) for x in f2]

#ENDF_files_list = os.listdir(ENDF_lib_path)
#DCHAIN_files_list = os.listdir(DCHAIN_lib_path)

missing_files_list = []

pstr = "Checking output DCHAIN directory\n"+DCHAIN_lib_path+'\nagainst source ENDF directory\n'+ENDF_lib_path+'\nfor missing files...\n'
print(pstr)

for i in range(len(ENDF_files_list)):
    
    file = ENDF_files_list[i]
    #Dname = file.replace('.','_')+'.dchainlib'
    
    filename = file
    name = filename.split('.')[0] 
        
    # Try to standardize the names a bit for the DCHAIN files so that the order of the final library will make sense
    # use format of: ZZZ-EE-AAA-MM.dchainlib where zeros pad numbers under 3 digits in length
    
    # Libs using zome variety of Z-E-A already:
    if lib_index in [0,1,6,8,9]: # ENDF8, ENDF7, JEFF, BROND, CINDL
        if lib_index in [0,1]: name = name[2:] # either ENDF lib, remove leading 'n-'
        parts = name.replace('_','-').split('-')
        z = '{:03d}'.format(int(parts[0]))
        sym = parts[1] 
        a_num = int("".join(filter(str.isdigit, parts[2]))) # numeric part of mass string
        a_alp = str("".join(filter(str.isalpha, parts[2]))) # alphabetic parts of mass string (may contain metastable info)
        if str(a_num) not in parts[2]: # accidentally grabbed numeric part of metastable tag as mass
            a_alp += str(a_num)[-1]
            a_num = int(str(a_num)[:-1])
        a = '{:03d}{}'.format(a_num,a_alp)
        new_name = z + '-' + sym + '-' + a + '_' + ENDF_lib_informal_name + '.dchainlib'
    
    # Libs using zome variety of EAm:
    elif lib_index in [2,3,4,5,7]: # JENDL/AD, JENDL4, EAF, FENDL, TENDL
        if lib_index in [7]: name = name[2:] # TENDL lib, remove leading 'n-'
        sym = name[0]
        a_str = ''
        if name[1].isalpha():
            sym += name[1]
        else:
            a_str += name[1]
        if len(name) > 2: a_str += name[2:]
        a_num = int("".join(filter(str.isdigit, a_str))) # numeric part of mass string
        a_alp = str("".join(filter(str.isalpha, a_str))) # alphabetic parts of mass string (may contain metastable info)
        if str(a_num) not in a_str: # accidentally grabbed numeric part of metastable tag as mass
            a_alp += str(a_num)[-1]
            a_num = int(str(a_num)[:-1])
        a = '{:03d}{}'.format(a_num,a_alp)
        z = '{:03d}'.format(Element_Sym_to_Z(sym))
        new_name = z + '-' + sym + '-' + a + '_' + ENDF_lib_informal_name + '.dchainlib'
    
    Dname = new_name
    
    if Dname not in DCHAIN_files_list:
        missing_files_list.append(file)

if len(missing_files_list)==0:
    print("All ENDF files were successfully converted!")
else:
    print('The following ENDF files were NOT successfully converted:')
    for i in range(len(missing_files_list)):
        print('\t'+missing_files_list[i])

print("\nDone.   ({:0.2f} seconds elapsed)".format(time.time()-start)) 