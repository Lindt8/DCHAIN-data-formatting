'''
Created on Oct 31, 2019

@author: Hunter
'''

'''
This script seeks to perform the same function as the 'gendf-dchain.f' script from Konno-san except be far
easier to read, troubleshoot, and expand to work on more than just the specific JENDL/AD-2017 library.
'''

import os
import sys
import numpy as np
import argparse 


def find(target, myList):
    '''
    Description:
        Search for and return the index of the first occurance of a value in a list.
        
    Inputs: 
        target = value to be searched for
        myList = list of values 
        
    Output:
        index of first instance of 'target' in 'myList'
    '''
    for i in range(len(myList)):
        if myList[i] == target:
            return i


# Folder containing all other relevant paths to this script
base_local_path = r"C:\work\\"    
        
        
# Take cmd arguments toggle
take_cmd_line_args =True      

use_mf8_for_product_ID = False 
# if True, use MF8 to identify reaction products where available and 
#   MT data and target Z and A where unavailable
# if False, exclusively use MT data and parent Z/A to determine product 
        

if take_cmd_line_args:
    
    # argparse tutorial: https://levelup.gitconnected.com/the-easy-guide-to-python-command-line-arguments-96b4607baea1
    parser = argparse.ArgumentParser(description='Convert a groupwise ENDF file from GROUPIE to DCHAIN format')
    parser.add_argument("--i", default='GENDF_xslib_in.txt',    type=str, required=True, help="Filepath to input GENDF file; path is absolute or relative to current working directory")
    parser.add_argument("--o", default='DCHAIN_xslib_out.txt', type=str, required=True, help="Filepath to output DCHAIN library file; path is absolute or relative to current working directory")
    parser.add_argument("--libname", default='unspecified',    type=str, required=True, help="descriptive name of the library's source, such as ENDF/B-VIII.0, JENDL-4.0u, etc.")
    
    
    args = parser.parse_args()
    ifile = args.i
    ofile = args.o
    lib_name = args.libname
    
    filepath = ifile

else:

    #filepath = r'E:\Google_Drive\Sync Locally\JAEA\JAEA_work_environment\JAEA postdoc\Induced_Activity_Project\SANDY\playing_with_modified_files\Pb208_nxs\endf71\ENDF\n-082_Pb_208.endf71-1'
    #filepath = r'E:\Google_Drive\Sync Locally\JAEA\JAEA_work_environment\JAEA postdoc\Induced_Activity_Project\SANDY\playing_with_modified_files\Pb208_nxs\fendl30\action_zone\GROUPIE.OUT'
    #base_filepath = base_local_path + r'JAEA postdoc\Induced_Activity_Project\SANDY\playing_with_modified_files\\'
    #filepath = base_filepath + r'Pb208_nxs\endf71\ENDF\n-082_Pb_208.endf71-1'
    #lib_name = 'ENBF/B-VII.1_SANDY-1'
    
    base_projectdir_path = base_local_path + r"JAEA_postdoc\Induced_Activity_Project\DCHAIN_data_formatting\ENDF-to-DCHAIN_xs_library_conversion\\"
    #                   0             1               2             3            4          5            6           7             8          9
    lib_names = ['ENDF/B-VIII.0','ENDF/B-VII.1','JENDL/AD-2017','JENDL-4.0','EAF-2010','FENDL/A-3.0','JEFF-3.3','TENDL-2017','BROND-3.1','CENDL-3.1']
    lib_folder_names = ['ENDF-B-VIIIp0_neutrons','ENDF-B-VIIp1_neutrons','jendl-ad2017_0K_fixed','jendl40-or-up-0k_20160106','EAF-2010-709g','FENDL-A-3p0','JEFF-3p3','TENDL-2017_nxs','BROND-3p1','CENDL-3p1']
    lib_informal_name = ['ENDF80','ENDF71','JENDLAD17','JENDL40','EAF10','FENDLA30','JEFF33','TENDL17','BROND31','CENDL31']
    lib_dchain_names = ['ENDF-B-8-0','ENDF-B-7-1','JENDL-AD17','JENDL-4-0-','EAF-2010--','FENDL-A-30','JEFF-3-3--','TENDL-2017','BROND-3-1-','CENDL-3-1-']
    
    lib_index = 4
    individual_filename = ''
    
    lib_name = lib_names[lib_index]
    ENDF_lib_path   = base_projectdir_path + r"ENDF-formatted_libraries\\" + lib_folder_names[lib_index] + r'\\'
    DCHAIN_lib_path = base_projectdir_path + r"DCHAIN-formatted_libraries\\" + lib_folder_names[lib_index] + r'\\'
    DCHAIN_final_lib_name = lib_dchain_names[lib_index]
    
    DCHAIN_base_lib_path = base_projectdir_path + r"DCHAIN-formatted_libraries\\"
    
    #ifile = ENDF_lib_path + 'N014.nt0'
    ifile = base_projectdir_path + r'action_zone\GROUPIE.OUT'
    #ofile = DCHAIN_lib_path + '007-N-014_JENDLAD17.dchainlib'
    ofile = DCHAIN_lib_path + '047-Ag-110mg_EAF10.dchainlib'
    lib_name = lib_names[lib_index]
    
    filepath = ifile



cw = 11 # endf number of characters per data column
metag = ['G ','M1','M2','M3']
metap = ['  ','M1','M2']
atom = ['H ','HE','LI','BE','B ','C ','N ','O ','F ','NE','NA','MG','AL','SI','P ',\
        'S ','CL','AR','K ','CA','SC','TI','V ','CR','MN','FE','CO','NI','CU','ZN',\
        'GA','GE','AS','SE','BR','KR','RB','SR','Y ','ZR','NB','MO','TC','RU','RH',\
        'PD','AG','CD','IN','SN','SB','TE','I ','XE','CS','BA','LA','CE','PR','ND',\
        'PM','SM','EU','GD','TB','DY','HO','ER','TM','YB','LU','HF','TA','W ','RE',\
        'OS','IR','PT','AU','HG','TL','PB','BI','PO','AT','RN','FR','RA','AC','TH',\
        'PA','U ','NP','PU','AM','CM','BK','CF','ES','FM','MD','NO','LR','RF','DB',\
        "SG","BH","HS","MT","DS","RG","CN","NH","FL","MC","LV","TS","OG"]
nog = 1968 # number of energy groups

max_num_MT = 900
max_num_Egroups = 3000

cs3 = np.zeros((max_num_MT,max_num_Egroups)) # Cross sections from MF3
cs10= np.zeros((max_num_MT,30,max_num_Egroups)) # Cross sections from MF10
nog3= np.zeros((max_num_MT),dtype=int)  # number of groups in each MF3 cross section
nog10=np.zeros((30,max_num_MT),dtype=int) # number of groups in each MF10 cross section
nons10=np.zeros((30),dtype=int) # stores number of final states listed in each MT for MF10
lfs10=np.zeros((30,max_num_MT),dtype=int) # stores the LFS value of the final states listed in each MT for MF10
iatom = np.zeros((max_num_MT))  # Z values of reaction products
imass = np.zeros((max_num_MT),dtype=int)  # A values of reaction products
react = [] # list of 3-character reaction ID strings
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

dA = [] # list of change in A for each neutron-induced MT reaction
for i in range(max_num_MT): dA.append(0)
dZ = [] # list of change in Z for each neutron-induced MT reaction
for i in range(max_num_MT): dZ.append(0)
#                      dA     dZ    reaction
dA[   4 ], dZ[ 4   ] =  0   , 0    # N, N  
dA[  16 ], dZ[ 16  ] =  -1  , 0    # N, 2N 
dA[  17 ], dZ[ 17  ] =  -2  , 0    # N, 3N 
dA[  18 ], dZ[ 18  ] =  0   , 0    # N, FIS
dA[  22 ], dZ[ 22  ] =  -4  , -2   # N, NA 
dA[  23 ], dZ[ 23  ] =  -12 , -6   # N, N3A
dA[  24 ], dZ[ 24  ] =  -5  , -2   # N, 2NA
dA[  25 ], dZ[ 25  ] =  -6  , -2   # N, 3NA
dA[  28 ], dZ[ 28  ] =  -1  , -1   # N, NP 
dA[  29 ], dZ[ 29  ] =  -8  , -4   # N, N2A
dA[  30 ], dZ[ 30  ] =  -9  , -4   # N, 2N2
dA[  32 ], dZ[ 32  ] =  -2  , -1   # N, ND 
dA[  33 ], dZ[ 33  ] =  -3  , -1   # N, NT 
dA[  37 ], dZ[ 37  ] =  -3  , 0    # N, 4N 
dA[  41 ], dZ[ 41  ] =  -2  , -1   # N, 2NP
dA[  42 ], dZ[ 42  ] =  -3  , -1   # N, 3NP
dA[  44 ], dZ[ 44  ] =  -2  , -2   # N, N2P
dA[  45 ], dZ[ 45  ] =  -5  , -3   # N, NPA
dA[ 102 ], dZ[ 102 ] =  1   , 0    # N, G  
dA[ 103 ], dZ[ 103 ] =  0   , -1   # N, P  
dA[ 104 ], dZ[ 104 ] =  -1  , -1   # N, D  
dA[ 105 ], dZ[ 105 ] =  -2  , -1   # N, T  
dA[ 106 ], dZ[ 106 ] =  -2  , -2   # N, HE3
dA[ 107 ], dZ[ 107 ] =  -3  , -2   # N, A  
dA[ 108 ], dZ[ 108 ] =  -7  , -4   # N, 2A 
dA[ 109 ], dZ[ 109 ] =  -11 , -6   # N, 3A 
dA[ 111 ], dZ[ 111 ] =  -1  , -2   # N, 2P 
dA[ 112 ], dZ[ 112 ] =  -4  , -3   # N, PA 
dA[ 113 ], dZ[ 113 ] =  -10 , -5   # N, T2A
dA[ 114 ], dZ[ 114 ] =  -9  , -5   # N, D2A
dA[ 115 ], dZ[ 115 ] =  -2  , -2   # N, PD 
dA[ 116 ], dZ[ 116 ] =  -3  , -2   # N, PT 
dA[ 117 ], dZ[ 117 ] =  -5  , -3   # N, DA 

dA[  11 ], dZ[ 11  ] =  -3  , -1   # N, 2ND 
dA[  34 ], dZ[ 34  ] =  -3  , -2   # N, NE 
dA[  35 ], dZ[ 35  ] =  -10 , -5   # N, ND2A 
dA[  36 ], dZ[ 36  ] =  -11 , -5   # N, NT2A 

# Handle some of the MTs not originally supported

skip_MTs = [
            1,  # total xs
            2,  # elastic scattering xs
            3,  # noneastic neutron cross section
            5,  # n,anything misc. reactions
            10, # total continuum reaction
            19, # redundant with 18
            20, # redundant with 18
            21, # redundant with 18
            27, # niche absorption, 
            38, # redundant with 18
            101,# neutron disappearance, rarely used
            151 # resonance parameters
            ]

for i in range(51,92): # n,n leaving target in excited state 1-40+; redundant with MT=4 which is the sum of all of these
    skip_MTs.append(i)

# Most higher reactions are also just redundant sub-components of earlier MT values
for i in range(150,900):
    skip_MTs.append(i)              


def prep_endf_sn_value(val):
    '''
    Some ENDF files omit the "E" in scientific notation.
    This script simply adds it back in to any string of a value, if necessary.
    '''
    if ('+' in val or '-' in val) and 'E' not in val:
        val = val.replace('-','E-')
        val = val.replace('+','E+')
    return val

#react = react[1:]

#if 'CENDL' in lib_name or 'BROND' in lib_name:
#    encoding_type = 'unicode_escape'
#else:
#    encoding_type = 'utf-8'

# Read ENDF file, extracting data needed for DCHAIN
li = -1 # line index
with open(filepath, encoding='ascii') as f: # 'utf-8'
    for line in f:
        #print(line)
        li += 1
        mf = int(prep_endf_sn_value(line[70:72]))
        mt = int(prep_endf_sn_value(line[72:76]))
        
        if li==0 or li==3: continue
        if li==1: 
            ZZZAAA = int(float(prep_endf_sn_value(line[1:11]))) # 1000*Z + A
            Z_target = int(ZZZAAA/1000)
            A_target = int(ZZZAAA%1000)
            if Z_target == 6:
                if A_target == 0:
                    A_target = 12 # replace natural carbon with just C-12
                    ZZZAAA = 6012
            continue
        if li==2: 
            meta = int(prep_endf_sn_value(line[43])) # metastable state, 0=gs, 1=1st metastable, etc.
            ZZZAAAM = 10*ZZZAAA + meta 
            continue
        if li==4:
            tempr = float(prep_endf_sn_value(line[0:12])) # temperature of measurement, in Kelvin 
            nwd   = int(prep_endf_sn_value(line[45:56]))  # number of following lines of descriptive text
            nxc   = int(prep_endf_sn_value(line[56:66]))  # number of records in the directory (MF and MT combinations)
            end_of_skip_li = li + nwd
            end_of_directory_li = end_of_skip_li + nxc 
            n_mf3 = 0 # number of valid MF3 entries
            n_mf10= 0 # number of valid MF10 entries
            mf3_mt_list = [] # list of MT entries for MF3
            mf10_mt_list = [] # list of MT entries for MF10
            continue
        if li <= end_of_skip_li: # skip all lines of descriptive text before table of contents
            continue
        if li <= end_of_directory_li: # count up number of MF3 and MF10 cross sections which will be read
            dmf = int(prep_endf_sn_value(line[29:33])) # directory listed MF
            dmt = int(prep_endf_sn_value(line[39:44])) # directory listed MT
            if dmf==3:# and dmt!=4:
                if dmt in skip_MTs: continue # skip entries not supported and/or needed by DCHAIN
                n_mf3 += 1
                mf3_mt_list.append(dmt)
                
            if dmf==10:
                if dmt in skip_MTs: continue # skip entries not supported and/or needed by DCHAIN
                n_mf10 += 1
                mf10_mt_list.append(dmt)
                
            continue
        
        # End of starting of file read, now parse blocks of MF and MT
        
        if mf==3:
            if mt in mf3_mt_list:
                mf3mti = find(mt,mf3_mt_list)
                line=next(f) # advance line
                li += 1
                ngroups = int(prep_endf_sn_value(line[62:66]))-1
                #print(li, ngroups)
                nog3[mf3mti] = ngroups
                line=next(f) # advance line
                li += 1
                line=next(f) # advance line
                li += 1
                # now in block of cross sections
                ngi = ngroups-1 
                ci1 = 0  + cw
                ci2 = 11 + cw
                while ngi >= 0:
                    if ci1 > 5*cw:
                        line=next(f)
                        ci1 = 0  + cw
                        ci2 = 11 + cw
                    cs3[mf3mti,ngi] = float(prep_endf_sn_value(line[ci1:ci2]))
                    ci1 += 2*cw
                    ci2 += 2*cw
                    ngi += -1
                line=next(f) # advance line after done reading cross sections
                li += 1
                if ngroups%3==0:
                    line=next(f) # advance extra line to skip final zero point of cross section
                    li += 1
        
        elif mf==8 and use_mf8_for_product_ID: # get reaction product identity
            if mt in mf3_mt_list:
                mf3mti = find(mt,mf3_mt_list)
                if iatom[mf3mti] == 0: # this value hasn't already been assigned
                    line=next(f) # advance line
                    li += 1
                    ZZZAAA_product = int(float(prep_endf_sn_value(line[1:11]))) # 1000*Z + A
                    Z_product = int(ZZZAAA_product/1000)
                    A_product = ZZZAAA_product%1000
                    iatom[mf3mti] = Z_product - 1
                    imass[mf3mti] = A_product
            
        elif mf==10:
            if mt in mf10_mt_list:
                mf10mti = find(mt,mf10_mt_list)
                ns = int(prep_endf_sn_value(line[50:55])) # number of final states in this MT
                nons10[mf10mti] = ns
                nsi = 0
                line=next(f) # advance line
                li += 1
                while nsi < ns:
                    ngroups = int(prep_endf_sn_value(line[56:66])) - 1 
                    nog10[nsi,mf10mti] = ngroups
                    lfs = int(prep_endf_sn_value(line[40:44]))
                    lfs10[nsi,mf10mti] = lfs
                    line=next(f) # advance line
                    li += 1
                    line=next(f) # advance line
                    li += 1
                    
                    # now in block of cross sections
                    ngi = ngroups-1
                    ci1 = 0  + cw
                    ci2 = 11 + cw
                    while ngi >= 0:
                        if ci1 > 5*cw:
                            line=next(f)
                            ci1 = 0  + cw
                            ci2 = 11 + cw
                        cs10[mf10mti,nsi,ngi] = float(prep_endf_sn_value(line[ci1:ci2]))
                        ci1 += 2*cw
                        ci2 += 2*cw
                        ngi += -1
                    line=next(f) # advance line
                    li += 1
                    if ngroups%3==0:
                        line=next(f) # advance extra line to skip final zero point of cross section
                        li += 1
                    
                    nsi += 1
                    

# populate iatom and imass for MTs without corresponding MF8 entries
for i in range(max_num_MT):
    if iatom[i]==0: # not yet defined by an MF8 MT entry
        iatom[i] = Z_target + dZ[i] -1 # subtract 1 since this will be used as an index
        imass[i] = A_target + dA[i]                
                    
missing_reaction_MTs = []
dxslib_text = ''    
# Now write new DCHAIN lib file
for i in range(n_mf3):
    iflg10 = None
    for j in range(n_mf10):
        if mf3_mt_list[i]==mf10_mt_list[j]:
            iflg10 = j
    if iflg10 != None:
        for k in range(nons10[iflg10]):
            
            if nog10[k,iflg10]==nog:
                nog10_extra = 0
            else:
                nog10_extra = 1
            
            im = k
            if mf3_mt_list[i]==4:
                special_k = k
                if k==0 and lfs10[k,iflg10]!=0:
                    im = 1
                elif k==1 and lfs10[k,iflg10]!=1:
                    if lfs10[0,iflg10]!=0:
                        im = 2
                    else: 
                        im = 1
                elif k==2 and lfs10[k,iflg10]!=2:
                    im = 2
                    #im = lfs10[k,iflg10]
            else:
                if k==0:
                    special_k=0
                else:
                    special_k = k-1
            
            #print(mf3_mt_list[i],mf10_mt_list[iflg10],nog10[k,i],nog10[k,iflg10],nog10_extra)
            
            header_text = ''    
            header_text += '{:7d}{:4d}{:1d}{:5d}   {:>2}{:3d}{:>2}(N,{:>3}){:>2}{:3d}{:>2}             1.0000E+00*\n'.format(ZZZAAAM,mf3_mt_list[i],special_k,nog10[k,iflg10]+nog10_extra,atom[Z_target-1],A_target,metap[meta],react[mf3_mt_list[i]],atom[int(iatom[mf3_mt_list[i]])],imass[mf3_mt_list[i]],metag[im])
            header_text += ' {}  ECCO 1968-GROUP\n\n'.format(lib_name)
            #print((ZZZAAAM,mf3_mt_list[i],special_k,nog10[k,iflg10]+nog10_extra,atom[Z_target-1],A_target,metap[meta],react[mf3_mt_list[i]],atom[int(iatom[mf3_mt_list[i]])],imass[mf3_mt_list[i]],metag[im]))
            #print(header_text)
            #print(nog10[k,i],nog10[k,iflg10],nog)
            
            for gi in range(nog10[k,iflg10]):
                if gi==0: dxslib_text += header_text # only add header if cross sections to be written exist
                if gi%6==0 and gi!=0: # and gi!=nog10[k,iflg10]-1:
                    dxslib_text += '\n'
                dxslib_text += '{:12.5E}'.format(cs10[iflg10,k,gi])
            
            if nog10[k,iflg10]!=nog: # or gi+1 != nog10[k,iflg10]+nog10_extra:
                gi += 1
                if gi%6==0: dxslib_text += '\n'
                dxslib_text += '{:12.5E}'.format(0.0)
            
            dxslib_text += '\n'
            
            if react[mf3_mt_list[i]]=='   ' and mf3_mt_list[i] not in missing_reaction_MTs:
                missing_reaction_MTs.append(mf3_mt_list[i])
                
    else:    
        header_text = '' 
        if nog3[i]==nog:
            if mf3_mt_list[i] != 18:
                header_text += '{:7d}{:4d}0{:5d}   {:>2}{:3d}{:>2}(N,{:>3}){:>2}{:3d}               1.0000E+00*\n'.format(ZZZAAAM,mf3_mt_list[i],nog3[i],atom[Z_target-1],A_target,metap[meta],react[mf3_mt_list[i]],atom[int(iatom[mf3_mt_list[i]])],imass[mf3_mt_list[i]])
            else:
                header_text += '{:7d}{:4d}0{:5d}   {:>2}{:3d}{:>2}(N,{:>3})                    1.0000E+00*\n'.format(ZZZAAAM,mf3_mt_list[i],nog3[i],atom[Z_target-1],A_target,metap[meta],react[mf3_mt_list[i]])
        else:
            header_text += '{:7d}{:4d}0{:5d}   {:>2}{:3d}{:>2}(N,{:>3}){:>2}{:3d}               1.0000E+00*\n'.format(ZZZAAAM,mf3_mt_list[i],nog3[i]+1,atom[Z_target-1],A_target,metap[meta],react[mf3_mt_list[i]],atom[int(iatom[mf3_mt_list[i]])],imass[mf3_mt_list[i]])
            
        header_text += ' {}  ECCO 1968-GROUP\n\n'.format(lib_name)
        #print((ZZZAAAM,mf3_mt_list[i],nog3[i],atom[Z_target-1],A_target,metap[meta],mf3_mt_list[i],atom[int(iatom[i])],imass[i]))
        #print(header_text)
        
        
        for gi in range(nog3[i]):
            if gi==0: dxslib_text += header_text # only add header if cross sections to be written exist
            if gi%6==0 and gi!=0: # and gi!=nog3[i]-1: # exclude -1?
                dxslib_text += '\n'
            dxslib_text += '{:12.5E}'.format(cs3[i,gi])

        if nog3[i]!=nog:
            gi += 1
            if gi%6==0: dxslib_text += '\n'
            dxslib_text += '{:12.5E}'.format(0.0)

        dxslib_text += '\n'
        
        if react[mf3_mt_list[i]]=='   ' and mf3_mt_list[i] not in missing_reaction_MTs:
            missing_reaction_MTs.append(mf3_mt_list[i])
        
        
    iflg10 = None # reset this flag

#print(dxslib_text)
if len(missing_reaction_MTs) > 0: print('The following reaction MTs are not currently described:\n',missing_reaction_MTs)

dxslib_text = dxslib_text.replace('\n\n\n','\n') # fix for instances of accidental addition of 2 new lines between end of one entry and start of the next
dxslib_text = dxslib_text.replace('0.00000E+00\n 0.00000E+00\n 0.00000E+00\n','0.00000E+00\n') # fix for instances of accidental addition of 2 new lines between end of one entry and start of the next

if take_cmd_line_args:
    outfile = ofile
else:
    #outfile = r'E:\Google_Drive\Sync Locally\JAEA\JAEA_work_environment\JAEA postdoc\Induced_Activity_Project\SANDY\playing_with_modified_files\Pb208_nxs\fendl30\DCHAIN_formatted_xs_test.txt'
    #outfile = base_filepath + r'Pb208_nxs\endf71\ENDF\n-082_Pb_208.endf71-1.dchainlib'
    outfile = ofile

#print(dxslib_text)
#sys.exit()

f2 = open(outfile,"w+")
f2.write(dxslib_text)
f2.close()

print('Done converting!')



