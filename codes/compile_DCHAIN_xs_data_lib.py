'''
Created on Apr 25, 2019

@author: Hunter
'''

'''
This script serves to compile all of the individual nuclide text files of
DCHAIN-formatted (from ENDF) nuclear data into the single file utilized by
DCHAIN.
'''

import numpy as np
import os
import sys
import matplotlib.pyplot as plt
import time
import re
from mendeleev import element
from bisect import bisect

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

def humansize(nbytes):
    '''
    Provided an integer describing a number of bytes, return a string in more
    human-readable units
    '''
    suffixes = ['B', 'KB', 'MB', 'GB', 'TB', 'PB']
    i = 0
    while nbytes >= 1024 and i < len(suffixes)-1:
        nbytes /= 1024.
        i += 1
    f = ('%.2f' % nbytes).rstrip('0').rstrip('.')
    return '%s %s' % (f, suffixes[i])

def ZAM_insert(index,Z,A,metastable,fielname):
    global Z_list, A_list, meta_list,sorted_file_list
    Z_list.insert(index,Z)
    A_list.insert(index,A)
    meta_list.insert(index,metastable)
    sorted_file_list.insert(index,filename)

def Element_Z_to_Sym(Z):
    '''
    Description:
        Returns elemental symbol for a provided atomic number Z        
    
    Inputs:
        Z = atomic number 
    
    Outputs:
        string of elemental symbol for element of atomic number Z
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
    i = int(Z)
    if i < 0 or i > len(elms): 
        print('Z={} is not valid, please select a number from 0 to 118 (inclusive).'.format(str(Z)))
        return None 
    return elms[i].strip()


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

# Folder containing all other relevant paths to this script
base_local_path = r"C:\work\\"
base_projectdir_path = base_local_path + r"JAEA_postdoc\Induced_Activity_Project\DCHAIN_data_formatting\ENDF-to-DCHAIN_xs_library_conversion\\"



#                   0             1               2             3            4          5            6           7             8          9         10
lib_names = ['ENDF/B-VIII.0','ENDF/B-VII.1','JENDL/AD-2017','JENDL-4.0','EAF-2010','FENDL/A-3.0','JEFF-3.3','TENDL-2017','BROND-3.1','CENDL-3.1','JENDL-5']
lib_folder_names = ['ENDF-B-VIIIp0_neutrons','ENDF-B-VIIp1_neutrons','jendl-ad2017_0K_fixed','jendl40-or-up-0k_20160106','EAF-2010-709g','FENDL-A-3p0','JEFF-3p3','TENDL-2017_nxs','BROND-3p1','CENDL-3p1','jendl5-n-act']
lib_informal_name = ['ENDF80','ENDF71','JENDLAD17','JENDL40','EAF10','FENDLA30','JEFF33','TENDL17','BROND31','CENDL31','JENDL5']
lib_dchain_names = ['ENDF-B-8-0','ENDF-B-7-1','JENDL-AD17','JENDL-4-0-','EAF-2010--','FENDL-A-30','JEFF-3-3--','TENDL-2017','BROND-3-1-','CENDL-3-1-','JENDL5-ACT']


lib_index = 10
update_all_libs = False #True # updates all libs, not just the one specified by lib_index
but_skip_TENDL = True # if update_all_libs = True, setting but_skip_TENDL = True causes TENDL to be skipped


'''
Sort through the list of files.  Each isotope/isomer file is identified and turned into a list of:
  - Atomic number         (int)
  - Atomic mass           (int)
  - Symbol                (str)
  - Metastable state      ('' or 'M')
  - contents of text file (str)

These lists are then arranged into a larger list, dlib_data, arranged in the order specified below.
  - Atomic number: low to high
  - Atomic mass: low to high
  - Metastable state: ground level first, metastable second
  
This is accomplished in 2 steps:
  1. Determine ordering of files to read in
  2. Read files and assemble database
  
CORRECTION:

With my new script for generating DCHAIN-formatted library files, they are already in the correct order for reading.  
Therefore, this sorting stage is no longer necessary.
  
'''

sort_order_of_files = False 
# This option controls whether this script will attempt to separately reorder the files.
# Since the new gendf-2-dchain.py script produces files with names that automatically
# place everything in a sensible order, this is no longer necessary.

apply_formating_conformity_checks = True
# This option checks if files added to the DCHAIN library follow DCHAIN formatting rules
# and corrects them as needed.
    
filter_TENDL_rxns_with_products_missing_decay_data = True 
# TENDL is a silly library with every physically possible reaction; unfortunately, 
# it does not have a decay database (MF8 MT457) to accompany it.  Thus, for many
# reactions, the products are not present in the decay data file.  Setting this
# variable to True causes all reactions involving nuclides for which decay data 
# is not present in either ENDF/B-VIII.0-RDD or JENDL/DDF-2015 libraries to not
# be written to the DCHAIN cross section file either.

filter_rxns_with_zero_total_xs = True
# Some libraries have many reactions with zero probability of 
# occurring, and these should just be excluded from DCHAIN.

filter_nn_rxns_with_identical_target_and_product = True 
# Some libraries include (n,n) reactions leading to the same target and product nuclides.
# This only removes (n,n) reactions for which the isomeric state does not change.

print_rejected_reactions = False

#check_for_excess_newlines = True 
# delete any newline characters that shouldn't be there

make_toi_style_plot = False

make_list_of_reactions_file = True # Make a separate file listing all reactions contained in the library



if update_all_libs:
    process_libi_list = range(len(lib_names))
    if but_skip_TENDL:
        process_libi_list = [i for i in process_libi_list if i!=7]
else:
    process_libi_list = [lib_index]


for lib_index in process_libi_list:
    
    lib_name = lib_names[lib_index]
    ENDF_lib_path   = base_projectdir_path + r"ENDF-formatted_libraries\\" + lib_folder_names[lib_index] + r'\\'
    DCHAIN_lib_path = base_projectdir_path + r"DCHAIN-formatted_libraries\\" + lib_folder_names[lib_index] + r'\\'
    DCHAIN_final_lib_name = lib_dchain_names[lib_index]
    
    DCHAIN_base_lib_path = base_projectdir_path + r"DCHAIN-formatted_libraries\\"
    
    # User specified path for DCHAIN library of individual files
    #DCHAIN_lib_path = base_projectdir_path + r"DCHAIN-formatted_libraries\jendl-ad2017_0K_fixed\\"
    #DCHAIN_base_lib_path = base_projectdir_path + r"DCHAIN-formatted_libraries\\"
    
    # UPDATE THIS TO ACCEPT COMMAND LINE INPUT FOR THIS VARIABLE?
    #DCHAIN_final_lib_name = 'jendlad2017-pure'
    
    
    
    dfiles_list = os.listdir(DCHAIN_lib_path)
    dlib_data = []
    
    pstr = "Parsing output DCHAIN directory for {} lib... \n\t".format(lib_name)+DCHAIN_lib_path+'\n'
    print(pstr)
    
    
    
    sorted_file_list = []
    Z_list = []
    A_list = []
    
    if sort_order_of_files:
    
        meta_list = []
        
        for i in range(len(dfiles_list)):
            filename = dfiles_list[i]
            if 'pt0' in filename:  # Ignore proton cross section for Fe56, maybe reinclude later?
                print('\tfile '+filename+' skipped')
                continue
            filepath = DCHAIN_lib_path + filename
            name = filename.split('_')[0]
            #print(name)
            
            if name[-1]=='M': # exception for metastable isotopes
                metastable = 'M'
                name = name[:-1]
            else:
                metastable = ''
            
            AAA = name[-3:]
            A = int(AAA)
            
            symbol = name.replace(AAA,'') 
            
            Z = Element_Sym_to_Z(symbol)
            
            # First iteration, no sorting
            if i==0:
                ZAM_insert(0,Z,A,metastable,filename)
                continue
            
            # Otherwise, sorting necessary
            if Z < Z_list[0]: # if item belongs at front of list
                ZAM_insert(0,Z,A,metastable,filename)
                continue
            if Z > Z_list[-1]: # if item belongs at end of list
                ZAM_insert(len(Z_list),Z,A,metastable,filename)
                continue
            
            # Z -  Atomic number
            # First determine action if no duplicates in list
            if Z not in Z_list:
                index = bisect(Z_list,Z)
                ZAM_insert(index, Z, A, metastable,filename)
            else: # duplicate Zs exist
                # Grab indices of duplicates
                dup_Z_i = [i for i, x in enumerate(Z_list) if x == Z]
                
                # A - Atomic mass
                A_vals = []
                for dzi in dup_Z_i:
                    A_vals.append(A_list[dzi])
                # First determine if no duplicates
                if A not in A_vals:
                    # If no duplicates, find appropriate location
                    Aval_index = bisect(A_vals, A)
                    if Aval_index==len(dup_Z_i):
                        index = dup_Z_i[-1]+1
                    else:
                        index = dup_Z_i[Aval_index]
                    ZAM_insert(index, Z, A, metastable,filename)
                else: # duplicate As exist
                    # Grab indices of duplicates
                    dup_Avi = [i for i, x in enumerate(A_vals) if x == A]
                    meta_zi = []
                    for k in range(len(dup_Avi)):
                        meta_zi.append(dup_Z_i[dup_Avi[k]])
                    
                    if len(meta_zi)>1: 
                        print('Encountered more than one metastable state; the code currently does not support this.')
                        sys.exit()
                    
                    # M - Metastable/isomers
                    # This will currently assume only a single metastable state possible per isotope
                    # The code will need updating to handle additional isomers.
                    meta_index = meta_zi[0]
                    if meta_list[meta_index] == '': # ground state already present
                        index = meta_index+1
                    else: # metastable state already present, need to insert ground state before
                        index = meta_index
                    
                    ZAM_insert(index, Z, A, metastable,filename)
    else:
        for i in range(len(dfiles_list)):
            filename = dfiles_list[i]
            if '.dchainlib' not in filename: continue
            filepath = DCHAIN_lib_path + filename
            name = filename.split('_')[0]
            parts = name.split('-')
            Z = int(parts[0])
            if Z<1: continue # skip neutron file
            Z_list.append(Z)
            A_list.append(int(parts[2][:3]))
            sorted_file_list.append(filename)
                
                
    #print(Z_list)
    #print(A_list)    
    #print(meta_list)     
    
    if filter_TENDL_rxns_with_products_missing_decay_data and lib_index==7: # TENDL, sorting out rxns with missing decay data
        # Get list of available nuclides in decay data library
        nuclide_list_file = base_projectdir_path + 'nuclides_with_decay_data_ENDF8RDD-JENDLDDF2015.txt'
        f = open(nuclide_list_file)
        dcy_nuclides = []
        for line in f:
            dcy_nuclides.append('{:6}'.format(line.replace('\n','')))
    
    
    # diagnostic printing
    #for i in range(len(Z_list)):
    #    pstr = str(Z_list[i]) + '\t' + str(A_list[i]) + '\t' + (meta_list[i])
    #    print(pstr)
    
    nentries = len(sorted_file_list)
    print(str(nentries) + ' files sorted...     ({:0.2f} seconds elapsed)'.format(time.time()-start))
    
    
    if make_toi_style_plot:
        fig = plt.figure()
        ax  = plt.subplot(111)
        #fig.set_size_inches(5.25,4.5)
        plt.plot(Z_list,A_list,'s',c='b',markersize=4,markeredgewidth=0.5,markeredgecolor='k')
        plt.xlabel('Z')
        plt.ylabel('A')
        window_title = 'toi'
        plt.title('Available isotopes',fontsize=16)
        #plt.legend(loc='best')
        #plt.xscale('log')
        #plt.yscale('log')
        ax.set_xticks(np.arange(0,100,2), minor=True)
        ax.set_yticks(np.arange(0,300,5), minor=True)
        plt.grid(b=True, which='major', linestyle='-', alpha=0.25)
        plt.grid(b=True, which='minor', linestyle='-', alpha=0.10)
        plt.xlim([0,100])
        plt.ylim([0,270])
        fig.canvas.set_window_title(window_title)
        fig.tight_layout()
        plt.show()
    
    
    # Now compose ordered large file
    combined_text = '#######################################################################\n'
    
    fname = DCHAIN_base_lib_path + DCHAIN_final_lib_name + '_n_act_xs_lib'
    
    rxn_list_header = 'All reactions contained in the {} neutron activation cross section library\n'.format(lib_name)
    rxn_list_text = rxn_list_header
    rxn_list_text2 = rxn_list_header
    rxn_list_text3 = rxn_list_header
    
    with open(fname,"w+") as final_file:
        final_file.write(combined_text)
        for fi in range(len(sorted_file_list)):
            filepath = DCHAIN_lib_path + sorted_file_list[fi]
            file1 = open(filepath,"r")
            text = file1.read()
            file1.close()
            
            file_qualifies_for_writing = True
            
            
            if len(text) <= 10: # don't want to include empty files
                print('Warning: {} was empty'.format(sorted_file_list[fi]))
                file_qualifies_for_writing = False 
                
            if '000-' in sorted_file_list[fi]:
                print('Warning: {} is a neutron file or incorrectly identified as Z=0, skipping it'.format(sorted_file_list[fi]))
                file_qualifies_for_writing = False 
                
            if '-000' in sorted_file_list[fi]:
                if '006-C' in sorted_file_list[fi]:
                    print('Warning: {} is a natural element, not isotope, file; this case treats C-nat = C-12'.format(sorted_file_list[fi]))
                else:
                    print('Warning: {} is a natural element, not isotope, file; file is excluded from DCHAIN library'.format(sorted_file_list[fi]))
                    file_qualifies_for_writing = False 
            
            if not file_qualifies_for_writing: continue
            
            if apply_formating_conformity_checks:
                lines = text.split('\n')
                #text2 = text 
                text = ''
                li = 0
                for line in lines:
                    li += 1
                    
                    if '1.0000E+00*' in line and make_list_of_reactions_file and file_qualifies_for_writing:
                        rt = line[20:41]
                        reaction_text = rt[0] + rt[1:14].lower() + rt[14] + rt[15:].lower()
                        if not (filter_TENDL_rxns_with_products_missing_decay_data and lib_index==7): # This is written separately for TENDL if being filtered
                            rxn_list_text += '{}\n'.format(reaction_text)
                    
                    if len(line)>75:
                        print('Found non-conforming line at li={} in {}:'.format(str(li),sorted_file_list[fi]))
                        print('\t\t{}'.format(line))
                        line = line[:72] + '\n' + line[72:] 
                        print('\tCorrected to:\n\t\t{}'.format(line.replace('\n','\n\t\t')))
                    text += line + '\n'
                text = text[:-1] # remove extra final newline at end of each file
            
            
            
            if filter_TENDL_rxns_with_products_missing_decay_data and lib_index==7: # TENDL
                # Need to only write reactions whose targets and products are available in the decay data lib
                text2 = ''
                lines = text.split('\n')
                li = 0
                for line in lines:
                    li += 1
                    if '1.0000E+00*' in line:
                        rt = line[20:41]
                        reaction_text = rt[0] + rt[1:14].lower() + rt[14] + rt[15:].lower()
                        target = rt[0]  + rt[1:8].lower()
                        product= rt[14] + rt[15:22].lower()
                        
                        if target[5]=='g':
                            target = target[0:5] + ' ' 
                        elif target[5]=='m':
                            if target[6]=='1':
                                target = target[0:5] + 'm' 
                            elif target[6]=='2':
                                target = target[0:5] + 'n' 
                            elif target[6]=='3':
                                target = target[0:5] + 'o' 
                            elif target[6]=='4':
                                target = target[0:5] + 'p' 
                            elif target[6]=='5':
                                target = target[0:5] + 'q' 
                            else: 
                                print('Found absurd isomer; look into it.')
                        target = target[:6]
                        
                        if product[5]=='g':
                            product = product[0:5] + ' ' 
                        elif product[5]=='m':
                            if product[6]=='1':
                                product = product[0:5] + 'm' 
                            elif product[6]=='2':
                                product = product[0:5] + 'n' 
                            elif product[6]=='3':
                                product = product[0:5] + 'o' 
                            elif product[6]=='4':
                                product = product[0:5] + 'p' 
                            elif product[6]=='5':
                                product = product[0:5] + 'q' 
                            else: 
                                print('Found absurd isomer; look into it.')
                        product = product[:6]
                        
                        if target in dcy_nuclides and product in dcy_nuclides:
                            decay_lib_supports_rxn = True 
                            rxn_list_text += '{}\n'.format(reaction_text)
                        else:
                            decay_lib_supports_rxn = False
                    
                    if decay_lib_supports_rxn:
                        text2 += line + '\n'
                    
                        
                # remove redundant final extra newline character, if present
                if text2[-2:] == '\n\n': text2 = text2[:-1] 
                text = text2 # overwrite file text with only reactions with supported decay data
                
            if filter_rxns_with_zero_total_xs:
                text2 = ''
                entry_text = ''
                lines = text.split('\n')
                li = 0
                xs = [0.0]
                valid_rxn = False
                for line in lines:
                    li += 1
                    if '1.0000E+00*' in line:
                        # evaluate previous entry
                        if sum(xs)>0:
                            valid_rxn = True 
                        else:
                            valid_rxn = False
                            
                        if valid_rxn:
                            text2 += entry_text
                            rxn_list_text2 += '{}\n'.format(reaction_text)
                        else:
                            if li>3 and print_rejected_reactions:
                                print('\tRejected rxn, zero cross section: {}'.format(reaction_text))
                        
                        ngrps = int(line[13:17])
                        rt = line[20:41]
                        reaction_text = rt[0] + rt[1:14].lower() + rt[14] + rt[15:].lower()
                        target = rt[0:7]
                        product= rt[14:21]
                        rxn_str = rt[7:14].replace(' ','')
                        
                        # reset for next entry
                        xs = []
                        entry_text = ''
                    
                    entry_text += line + '\n'
                    
                    if len(line)>3 and '1.0000E+00*' not in line and 'ECCO 1968' not in line: # in xs data
                        for item in line.split():
                            xs.append(float(item))
                    
                # evaluate final entry
                if sum(xs)>0:
                    valid_rxn = True 
                else:
                    valid_rxn = False
                    
                if valid_rxn:
                    text2 += entry_text
                    rxn_list_text2 += '{}\n'.format(reaction_text)
                
                # remove redundant final extra newline character, if present
                if text2[-2:] == '\n\n': text2 = text2[:-1]
                text = text2 # overwrite file text with only reactions with only valid transmuting reactions
                rxn_list_text = rxn_list_text2 # overwrite reaction list catalog file with only valid transmuting reactions
            
            if filter_nn_rxns_with_identical_target_and_product:
                text2 = ''
                lines = text.split('\n')
                li = 0
                for line in lines:
                    li += 1
                    if '1.0000E+00*' in line:
                        rt = line[20:41]
                        reaction_text = rt[0] + rt[1:14].lower() + rt[14] + rt[15:].lower()
                        target = rt[0:7]
                        product= rt[14:21]
                        rxn_str = rt[7:14].replace(' ','')
                        
                        # For consistency in this comparison, remove "g" from ground states
                        if target[5] =='G': target  = target[0:5]  + '  '
                        if product[5]=='G': product = product[0:5] + '  '
                        
                        if target==product and rxn_str=='(N,N)':
                            valid_rxn = False
                            #print('\t Removed unwanted reaction: {}'.format(reaction_text))
                            if print_rejected_reactions: 
                                print('\tRejected rxn, no transmutation:   {}'.format(reaction_text))
                        else:
                            valid_rxn = True 
                            rxn_list_text3 += '{}\n'.format(reaction_text)
                    
                    if valid_rxn:
                        text2 += line + '\n'
                
                # remove redundant final extra newline character, if present
                if text2[-2:] == '\n\n': text2 = text2[:-1]
                text = text2 # overwrite file text with only reactions with only valid transmuting reactions
                rxn_list_text = rxn_list_text3 # overwrite reaction list catalog file with only valid transmuting reactions
                    
            if file_qualifies_for_writing:
                final_file.write(text)
    
    if make_list_of_reactions_file:
        fname2 = DCHAIN_base_lib_path + DCHAIN_final_lib_name + '_n_reaction_list.txt'
        f2 = open(fname2,"w+")
        f2.write(rxn_list_text)
        f2.close() 
        
        # print summary of number of reactions and nuclides.
        li = 0
        unique_nuclides = []
        nrxns = 0
        for line in rxn_list_text.split('\n'):
            li += 1
            if li==1:
                continue # skip header line
            if len(line)>3:
                if line[:7] not in unique_nuclides: 
                    unique_nuclides.append(line[:7])
                nrxns += 1
        print('\t{} summary - Number of target nuclides = {}; Number of reactions = {}'.format(lib_name,len(unique_nuclides),nrxns))
            
    
    '''
    # Old method, has issues with huge TENDL library
    for fi in range(len(sorted_file_list)):
        filepath = DCHAIN_lib_path + sorted_file_list[fi]
        file1 = open(filepath,"r")
        text = file1.read()
        file1.close()
        
        if len(text) > 10: # don't want to include empty files
            combined_text += text
        else:
            print('Warning: {} was empty'.format(sorted_file_list[fi]))
    
    
    # Save library file
    fname = DCHAIN_base_lib_path + DCHAIN_final_lib_name
    f2 = open(fname,"w+")
    f2.write(combined_text)
    f2.close() 
    '''
    
    print('\nAll text has been compiled...     ({:0.2f} seconds elapsed)\nDCHAIN library for {} is now complete!\nThe filesize is: {}\n'.format(time.time()-start,lib_name,humansize(os.path.getsize(fname))))
    



    
print("\nDone.   ({:0.2f} seconds elapsed)".format(time.time()-start)) 
