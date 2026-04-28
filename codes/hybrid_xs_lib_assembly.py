'''
Created on Mar 3, 2020

@author: Hunter
'''
'''
This script seeks to assemble hybrid neutron reaction cross section libraries by combining
data from a variety of sources.

It will piece together data from existing DCHAIN-formatted xs libs
'''

import numpy as np
import os
import sys
import matplotlib.pyplot as plt
import time
import re
import bisect
import unicodedata as ud
from Hunters_tools import *   # see: https://github.com/Lindt8/Hunters-tools

# Timer start
start = time.time()


# Folder containing all other relevant paths to this script
base_local_path = r"C:\work\\"
lib_path = base_local_path + r'JAEA_postdoc\Induced_Activity_Project\DCHAIN_data_formatting\ENDF-to-DCHAIN_xs_library_conversion\DCHAIN-formatted_libraries\\'


#                   0             1               2             3            4          5            6           7             8          9         10
lib_names = ['ENDF/B-VIII.0','ENDF/B-VII.1','JENDL/AD-2017','JENDL-4.0','EAF-2010','FENDL/A-3.0','JEFF-3.3','TENDL-2017','BROND-3.1','CENDL-3.1','JENDL-5']
lib_folder_names = ['ENDF-B-VIIIp0_neutrons','ENDF-B-VIIp1_neutrons','jendl-ad2017_0K_fixed','jendl40-or-up-0k_20160106','EAF-2010-709g','FENDL-A-3p0','JEFF-3p3','TENDL-2017_nxs','BROND-3p1','CENDL-3p1','jendl5-n-act']
lib_informal_name = ['ENDF80','ENDF71','JENDLAD17','JENDL40','EAF10','FENDLA30','JEFF33','TENDL17','BROND31','CENDL31','JENDL5']
lib_dchain_names = ['ENDF-B-8-0','ENDF-B-7-1','JENDL-AD17','JENDL-4-0-','EAF-2010--','FENDL-A-30','JEFF-3-3--','TENDL-2017','BROND-3-1-','CENDL-3-1-','JENDL5-ACT']


combo_choice = 0
make_all_hybrid_libs = True # compiles all hybrid libs, not just the one specified by combo_choice


if make_all_hybrid_libs:
    hybrid_combos_list = [0,1,2,3]
else:
    hybrid_combos_list = [combo_choice]

for combo_choice in hybrid_combos_list:
    
    if combo_choice == 0:
        #pref_lib_order = [2,3,0,6,5]
        #pref_lib_informal_name = 'hybrid_JAD17-J4-E8-JF33-FA30'
        pref_lib_order = [10,2,5,3,0,6]
        pref_lib_informal_name = 'hybrid_JAD17-FA30-J4-E8-JF33'
        pref_lib_dchain_name = 'h-JP-US-EU'
    elif combo_choice == 1: 
        #pref_lib_order = [0,2,3,6,5]
        #pref_lib_informal_name = 'hybrid_E8-JAD17-J4-JF33-FA30'
        pref_lib_order = [0,10,2,5,3,6]
        pref_lib_informal_name = 'hybrid_E8-JAD17-FA30-J4-JF33'
        pref_lib_dchain_name = 'h-US-JP-EU'
    elif combo_choice == 2: 
        #pref_lib_order = [6,5,0,2,3]
        #pref_lib_informal_name = 'hybrid_JF33-FA30-E8-JAD17-J4'
        pref_lib_order = [5,10,2,6,0,3]
        pref_lib_informal_name = 'hybrid_FA30-JAD17-JF33-E8-J4'
        pref_lib_dchain_name = 'h-EU-US-JP'
    elif combo_choice == 3:
        pref_lib_order = [10,2,3]
        pref_lib_informal_name = 'hybrid_JENDL/AD-2017+4.0'
        pref_lib_dchain_name = 'h-JENDLAD4'
#    elif combo_choice == 4:
#        pref_lib_order = [2,5,3,0,6]
#        pref_lib_informal_name = 'hybrid_JAD17-FA30-J4-E8-JF33'
#        pref_lib_dchain_name = 'h-JAFJ4E8J'
    
    
    print('\nAssembling {} ({}) hybrid xs data library.'.format(pref_lib_informal_name,pref_lib_dchain_name))
    
    react = [] # list of 3-character reaction ID strings
    max_num_MT = 900
    for i in range(max_num_MT): react.append('   ')
    react[4]  ='N  '
    react[16] ='2N '
    react[17] ='3N '
    react[18] ='FIS'
    react[22] ='NA '
    react[23] ='N3A'
    react[24] ='2NA'
    react[25] ='3NA'
    react[28] ='NP '
    react[29] ='N2A'
    react[30] ='2N2'
    react[32] ='ND '
    react[33] ='NT '
    react[37] ='4N '
    react[41] ='2NP'
    react[42] ='3NP'
    react[44] ='N2P'
    react[45] ='NPA'
    react[102]='G  '
    react[103]='P  '
    react[104]='D  '
    react[105]='T  '
    react[106]='HE3'
    react[107]='A  '
    react[108]='2A '
    react[109]='3A '
    react[111]='2P '
    react[112]='PA '
    react[113]='T2A'
    react[114]='D2A'
    react[115]='PD '
    react[116]='PT '
    react[117]='DA '
    
    react[11] ='2ND'
    react[34] ='NE ' # E = He-3
    react[35] ='ND2' # n + d + 2a
    react[36] ='NT2' # n + t + 2a
    
    lib_entry_catalog_list = []
    lib_entry_text_list = []
    lib_entry_ZZZAAAM0MT_vals = [] # ZZZAAAM0MT = MT + (1e3)*M + (1e4)*A + (1e7)*Z
    lib_rxn_raw_text_list = [] # contain's DCHAIN-formatted reaction strings
    
    for libi in pref_lib_order:
        libfile = lib_path + lib_dchain_names[libi] + '_n_act_xs_lib'
        logfile = lib_path + lib_dchain_names[libi] + '_n_reaction_list.txt'
        lib_name = lib_names[libi]
        print("Parsing {} ... ({:0.2f} seconds elapsed)".format(lib_name,time.time()-start))
        
        file1 = open(libfile,"r")
        text = file1.read()
        file1.close()
        lines = text.split('\n')
        
        li = 0
        for line in lines:
            li += 1
            if li==1: continue # skip first line
            if '1.0000E+00*' in line:
                rt = line[20:41]
                rxn_raw = rt[10:13]
                reaction_text = rt[0] + rt[1:14].lower() + rt[14] + rt[15:].lower() + '     ' + lib_name
                target = rt[0]  + rt[1:7].lower()
                product= rt[14] + rt[15:22].lower()
                MT = react.index(rxn_raw)
                Z_tar = Element_Sym_to_Z(target[:2])
                A_tar = int(target[2:5])
                if target[-2:]=='  ' or target[-2:]=='g ':
                    M_tar = 0
                else:
                    M_tar = int(target[-1])
                ZZZAAAM0MT = MT + int(1e3)*M_tar + int(1e4)*A_tar + int(1e7)*Z_tar
                
                # for consistency, replace ground state "G" with " "
                rt_comp = rt 
                if rt_comp[5] == "G": rt_comp = rt_comp[:5] + " " + rt_comp[6:]
                if rt_comp[19]== "G": rt_comp = rt_comp[:19] + " " + rt_comp[20:]
                
                novel_rxn = False
                if rt_comp not in lib_rxn_raw_text_list: 
                    # Now check to see if similar rxn but to different isomeric state already is present
                    if ZZZAAAM0MT not in lib_entry_ZZZAAAM0MT_vals:  # this target and reaction channel combination not yet present
                        novel_rxn = True
                    else: # need to do checks on what product isomeric states are present
                        # if product in general state "XxAAA  " is present, no more isomeric states should be added
                        # likewise, if any other isomeric states are already present, do not add "XxAAA  " 
                        # otherwise, just make sure not adding an isomeric state already present
                        if product[5:7]=='  ': # trying to add a rxn producing all isomers
                            novel_rxn = False  # if target + MT already present, then there is no room for a sum over all product isomers result
                        else: # trying to add a rxn producing a specific isomer
                            indices = [i for i, x in enumerate(lib_entry_ZZZAAAM0MT_vals) if x == ZZZAAAM0MT]
                            if any([lib_entry_catalog_list[i][19:21]=="  " for i in indices]): # if any total production xs already present
                                novel_rxn = False 
                            elif product[5:7] in [lib_entry_catalog_list[i][19:21] for i in indices]: # do not add an isomeric state already present
                                novel_rxn = False
                            else:
                                novel_rxn = True
                        
                    if novel_rxn:
                        #if ZZZAAAM0MT not in lib_entry_ZZZAAAM0MT_vals:
                        #    i = bisect.bisect(lib_entry_ZZZAAAM0MT_vals, ZZZAAAM0MT)
                        #else: # target + rxn already present, sort by product isomeric state
                        i = bisect.bisect(lib_entry_ZZZAAAM0MT_vals, ZZZAAAM0MT) 
                        # bisect should insert right of existing entry, if present, and libs should have isomeric states in order, 
                        #  meaning extra code is probably not necessary to handle positioning of product isomeric states
                            
                        lib_entry_catalog_list.insert(i,reaction_text + '\n')
                        lib_entry_text_list.insert(i,line + '\n')
                        lib_entry_ZZZAAAM0MT_vals.insert(i,ZZZAAAM0MT)
                        lib_rxn_raw_text_list.insert(i,rt_comp)
                        
            else:
                if novel_rxn: 
                    lib_entry_text_list[i] += line + '\n'
                    if lib_entry_text_list[i][-2:]=='\n\n': 
                        if lib_entry_text_list[i][-3]!='P': # P is from "ECCO 1968-GROUP" which *should* be followed by two newline characters
                            lib_entry_text_list[i] = lib_entry_text_list[i][:-1]
    
    
    # now write new files
    
    # catalog file
    print("Assembling catalog file ... ({:0.2f} seconds elapsed)".format(time.time()-start))
    log_text = 'All reactions contained in the {} ({}) hybrid neutron activation cross section library\n'.format(pref_lib_informal_name,pref_lib_dchain_name)
    lib_entry_catalog_list = [log_text] + lib_entry_catalog_list
    fname2 = lib_path + pref_lib_dchain_name + '_n_reaction_list.txt'
    with open(fname2,"w+") as filehandle:
        for listitem in lib_entry_catalog_list:
            filehandle.write('%s' % listitem)
    
    # lib file
    print("Assembling library file ... ({:0.2f} seconds elapsed)".format(time.time()-start))
    lib_text = '#######################################################################\n'
    
    lib_entry_text_list = [lib_text] + lib_entry_text_list
    fname1 = lib_path + pref_lib_dchain_name + '_n_act_xs_lib'
    with open(fname1,"w+") as filehandle:
        for listitem in lib_entry_text_list:
            filehandle.write('%s' % listitem)
    
    




print("\nDone.   ({:0.2f} seconds elapsed)".format(time.time()-start)) 