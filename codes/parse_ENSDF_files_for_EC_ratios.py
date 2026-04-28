'''
Created on May 15, 2019

@author: Hunter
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


def process_EC_ENSDF_record(line):
    global I_bp, I_ec, I_tot, dI_bp, dI_ec, dI_tot, EC_energy
    if line[7] != 'E':
        print('Non-EC record passed to EC record reader.')
        pass
    
    EC_energy.append(line[9:19])
    
    I_bp.append(  line[21:29])
    dI_bp.append( line[29:31])
    
    I_ec.append(  line[31:39])
    dI_ec.append( line[39:41])
    
    I_tot.append( line[64:74])
    dI_tot.append(line[74:76])
    
    return

def process_level_ENSDF_record(line):
    if line[7] != 'L':
        print('Non-level record passed to level record reader.')
        pass
    
    ms = line[77:79] # metastable note; 'M ' or 'M1' (m) or 'M2' (n)

def calculate_Ibp_from_Q_and_A_original(Q,A):
    '''
    Input:  Q (in MeV) and A of parent isotope undergoing B+/EC decay
    Output: fraction of B+/EC decays going the B+ route, yielding a positron
    '''
    Q1 = 1.022 + (5.8e-3)*A # threshold energy for B+ reaction
    Q2 = 2*Q1 
    
    if Q < Q1:
        Ibp = 0.0
    elif Q >= Q1 and Q < Q2:
        Ibp = (Q/Q2) - 0.5
    else:
        Ibp = ((Q-Q2)/(10-Q2))*0.5 + 0.5
        
        if Ibp > 1.0: 
            Ibp = 1.0
    
    return Ibp


def calculate_Ibp_from_Q_and_A_new(Q,A):
    '''
    Input:  Q (in MeV) and A of parent isotope undergoing B+/EC decay
    Output: fraction of B+/EC decays going the B+ route, yielding a positron
    '''
    Q1 = 1.022 + (5.8e-3)*A # threshold energy for B+ reaction
    
    # Logistic function
    I = 1.0 # max value
    x = Q
    
    k = 169.68*A**(-1.118) # steepness ACTUAL FIT PARAMETERS
    x1 = (1e-4)*A**2 - 0.0039*A + 2.2187 # center of S ACTUAL FIT PARAMETERS
    
    if x < x1: # make left side of curve steeper
        m = 0.0031*A + 2.8169 # steepness multiplier for low Q ACTUAL FIT PARAMETERS (if using linear fit)
        k = m*k
        
    if k>5: k = 5
    
    if Q < Q1:
        Ibp = 0.0
    else:
        Ibp = I/(1+np.exp(-1*k*(x-x1))) 
    
    return Ibp

def calculate_Ibp_from_Q_and_A(Q,A):
    global IBp_function_to_use
    if IBp_function_to_use == 'original':
        return calculate_Ibp_from_Q_and_A_original(Q,A)
    if IBp_function_to_use == 'new':
        return calculate_Ibp_from_Q_and_A_new(Q,A)


# Timer start
start = time.time()

# Folder containing all other relevant paths to this script
base_local_path = r"C:\work\\"
base_projectdir_path = base_local_path + r"JAEA_postdoc\Induced_Activity_Project\DCHAIN_data_formatting\\"

# Specify relative paths to files to be searched and compared
ENSDF_folder_path = base_projectdir_path + r"ENDF-to-DCHAIN_decay_library_conversion\ENSDF-formatted_libraries\ensdf_190101\\"


calc_missing_I_from_Q = True
fi_IBp = 1 # 0 = old function, 1 = new function
IBp_function_names = ['original','new_v1']
IBp_functions = ['original','new']
IBp_function_to_use = IBp_functions[fi_IBp]

print('Parsing files...     ({:0.2f} seconds elapsed)'.format(time.time()-start))


files_list = os.listdir(ENSDF_folder_path)





iso_list = []   # List of isotopes undergoing EC/B+ decay
iso_E_level= [] # Energy level in keV of parent nuclide (0.0 for ground state)
iso_Q_vals = [] # Ground-state Q-value in keV
iso_dQ_vals= [] # Ground-state Q-value standard uncertainty

I_bp = []       # B+ intensity
I_ec = []       # EC intensity
I_tot = []      # total EC + B+ intensity
dI_bp = []      # B+ intensity standard uncertainty
dI_ec = []      # EC intensity standard uncertainty
dI_tot = []     # total EC + B+ intensity standard uncertainty
EC_energy = []  # Energy for electron capture to the level

BpEC_br = []    # B+/EC decay branching ratio

# Special lists for recording B+/EC parent record info
P_name = []
P_E = []
P_Q = []
P_mode = [] # specified decay mode

for file in files_list:
    
    # for testing, manually overwrite file
    #file = 'ensdf.024'
    
    fpath = (ENSDF_folder_path+file)
    #print('Processing {}    ({:0.2f} seconds elapsed)'.format(file,(time.time()-start)))
    
    f = open(fpath)
    lines = f.readlines()
    f.close()
    
    li = -1 # line index
    for line in lines:
        li += 1
        
        # Identification record
        if line[5:9] == '    ': 
            if ('EC DECAY' in line[9:39] or 'B+ DECAY' in line[9:39]): # and 'DECAY' in line[9:39]:
                in_decay_of_interest = True
            else:
                in_decay_of_interest = False
        
        # Keep track of parent of current decay product
        if line[5:9] == '  P ': 
            parent = line[:5]
            parent_E = line[9:19]
            #parent_dE = line[19:21]
            parent_Q = line[64:74]
            parent_dQ = line[74:76]
            
            if in_decay_of_interest:
                P_name.append(parent)
                P_E.append(parent_E)
                P_Q.append(parent_Q)
                if 'EC' in line[9:39]:
                    P_mode.append('EC') # specified decay mode
                elif 'B+' in line[9:39]:
                    P_mode.append('B+') # specified decay mode
                
            
        # Normalization record
        if line[5:9] == '  N ': 
            branching_ratio = line[31:39]
            NB = line[41:49]
            
        # entered electron capture record
        if line[5:9] == '  E ': 
            #print(line)
            
            iso_list.append(parent)
            iso_E_level.append(parent_E)
            iso_Q_vals.append(parent_Q)
            iso_dQ_vals.append(parent_dQ)
            
            process_EC_ENSDF_record(line)
            
            BpEC_br.append(branching_ratio)
    
    
    
    
    
    
    # print diagnostic table
    print_diagnostics = False #True
    if print_diagnostics:
        pstr = 'Parent\tE_level\t\tQ_avg\t\tdQ_avg\tE_EC\t\tI(B+)\t\tI(EC)\t\tI(B++EC)\tdI(B+)\tdI(EC)\tdI(B++EC)\n'
        for i in range(len(iso_list)):
            pstr += '{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\n'.format(iso_list[i],iso_E_level[i],iso_Q_vals[i],iso_dQ_vals[i],EC_energy[i],I_bp[i],I_ec[i],I_tot[i],dI_bp[i],dI_ec[i],dI_tot[i])
        
        
        print(pstr)
        
        '''
        print(iso_list)    # List of isotopes undergoing EC/B+ decay
        print(iso_E_level) # Energy level in keV of parent nuclide (0.0 for ground state)
        print(iso_Q_vals)  # Ground-state Q-value in keV
        print(iso_dQ_vals) # Ground-state Q-value standard uncertainty
        
        print('\n')
        
        print(I_bp)        # B+ intensity
        print(I_ec)        # EC intensity
        print(I_tot)       # total EC + B+ intensity
        
        print('\n')
        
        print(dI_bp)       # B+ intensity standard uncertainty
        print(dI_ec)       # EC intensity standard uncertainty
        print(dI_tot)      # total EC + B+ intensity standard uncertainty
        '''
    
    
    #break # cease iteration for post-loop testing

print("\nFile parsing now complete.   ({:0.2f} seconds elapsed)".format(time.time()-start)) 
print("Now composing DCHAIN-formatted EC/B+ decay ratio library\n")

# compile EC/B+ database

# variables needed for DCHAIN
Dparent = []
DIec = []
DIbp = []
Dnote = []
DQ = []


#DItot = [] # not printed to DCHAIN but necessary to normalize EC/B+ branching ratios to 1?
Zero_E_txt_strs = ['0+X       ','0.0+X     ','X         ','Y         ','0.0+Y     ',' 0+X      ','   0+Y    ',' X        ','  0+Y     ']
err_txt_old = ''
err_txt_old2 = ''
exception_Rh94m_printed = False


def ENSDF_iso_name_to_DCHAIN_iso_name(iso_name,E):
    global err_txt_old2, err_txt2
    Astr = iso_name[:3]
    name = iso_name[3] + iso_name[4].lower()
    base_name = name + Astr
    
    if E==0.0:
        Dname = base_name + " "
        return Dname
    
    else: # Isomer/metastable state must be determined
        # First, find various energies present of parent isotope in list
        E_list = []
        for j in range(len(iso_list)):
            if iso_name == iso_list[j]:
                Etxt = iso_E_level[j]
                if Etxt == '0         ': 
                    Eval = 0.0
                elif Etxt in Zero_E_txt_strs:
                    Eval = 0.0
                elif E_txt == 'X+0.0     ': 
                    # Handle exceptions with nonzero energy
                    if iso_name == ' 94RH': 
                        Eval = 300.0 # keV
                elif '+X' in E_txt:
                    Eval = float(Etxt.replace('+X',''))
                else:
                    Eval = float(Etxt)
                if Eval not in E_list:
                    E_list.append(Eval)
        
        if len(E_list)>3:
            print("More than 2 excited isomers found for",base_name,'with energies listed below')
            print(E_list)
        
        # now determine how this level shapes up with others present
        seq = sorted(E_list)
        index = seq.index(E)
        
        if '190TL' in iso_name: print(E_list)
        
        if index==0:
            err_txt2 = ('Lowest energy state for {} is not 0.0 but instead {} keV'.format(base_name,E))
            if err_txt2 != err_txt_old2:
                print(err_txt2)
                print('\tEnergy list:',E_list)
                err_txt_old2 = err_txt2
            isomer_txt = 'm'
        elif index==1:
            isomer_txt = 'm'
        elif index==2:
            isomer_txt = 'n' #FIX THIS FOR REAL DEFINITION OF ISOMER M1/M2 STATES
        
        Dname = base_name + isomer_txt
        return Dname
    


# First, duplicate decays should be consolidated to a single B+/EC per parent isotope

for i in range(len(iso_list)):
    
    # determine the DCHAIN-formatted string for parent isotope
    
    # First, handle exceptions related to isomers
    E_txt = iso_E_level[i]
    if E_txt == '0         ':
        E = 0.0
    elif E_txt == '0+X       ' or E_txt == '0.0+X     ' or E_txt == '0.0+Y     ' or E_txt == ' 0+X      ':
        E = 0.0
        err_txt = 'Note: nonstandard energy field of "{}" for {}, implying 2 decays from 2 different spin states with different half-lives'.format(iso_E_level[i],iso_list[i])
        if err_txt != err_txt_old:
            print(err_txt)
            err_txt_old = err_txt
    elif E_txt == 'X         ' or E_txt == 'Y         ' or E_txt == '   0+Y    ' or E_txt == ' X        ' or E_txt == '  0+Y     ':
        E = 0.0
        err_txt = 'Note: nonstandard energy field of "{}" for {}, implying 2+ decays from many different spin states with different half-lives'.format(iso_E_level[i],iso_list[i])
        if err_txt != err_txt_old:
            print(err_txt)
            err_txt_old = err_txt
    elif E_txt == 'X+0.0     ': 
        err_txt = 'Note: nonstandard energy field of "{}" for {}, implying 2 decays from 2 different spin states with different half-lives'.format(iso_E_level[i],iso_list[i])
        if err_txt != err_txt_old:
            print(err_txt)
            err_txt_old = err_txt
        # Handle exceptions with nonzero energy
        if iso_list[i] == ' 94RH': 
            E = 300.0 # keV
            if not exception_Rh94m_printed:
                print('\tEnergy level manually set equal to 300 keV for Rh-94m (from NNDC)')
                exception_Rh94m_printed = True
    elif '+X' in E_txt:
        E = float(E_txt.replace('+X',''))
        err_txt = 'Note: nonstandard energy field of "{}" for {}, implying 2 decays from 2 different spin states with different half-lives\n\tE set to {} keV'.format(iso_E_level[i],iso_list[i],str(E))
        if err_txt != err_txt_old:
            print(err_txt)
            err_txt_old = err_txt
    else:
        try:
            E = float(iso_E_level[i])
        except:
            print('Encountered energy that could not be converted to float')
            print(iso_list[i],iso_E_level[i])
            sys.exit()
    
    
    Dname = ENSDF_iso_name_to_DCHAIN_iso_name(iso_list[i],E)
    
    Q = float(iso_Q_vals[i])/1000 # convert from keV to MeV
    ibp = float(I_bp[i].replace('        ','0.0'))
    iec = float(I_ec[i].replace('        ','0.0'))
    br = float(BpEC_br[i].replace('        ','0.0'))
    
    #itot = float(I_tot[i].replace('        ','0.0'))
    #if itot == 0.0: itot = ibp + iec # correct for seemingly randomly missing Itot values
    
    if Dname not in Dparent: # new isotope to add to list
        Dparent.append(Dname)
        DIbp.append(ibp)
        DIec.append(iec)
        Dnote.append('  ')
        DQ.append(Q)
        continue
    
    # If existing entry, need to first identify index
    di = find(Dname,Dparent)
    
    DIbp[di] += ibp
    DIec[di] += iec
    
    
# Fix cases of suspiciously low beta+ decay intensities for high Q value situations
for i in range(len(Dparent)):
    if DQ[i] > 10.0 and DIbp[i] < 0.80:
        if calc_missing_I_from_Q:
            DIbp_calc = calculate_Ibp_from_Q_and_A(DQ[i],int(Dparent[i][2:5]))
            print('For {}, detected high Q ({:.2g} MeV) decay with suspiciously low I_B+ ({:.2g}%); I_B+ manually calculated to be {:g}% from Q'.format(Dparent[i],DQ[i],100*DIbp[i],100*DIbp_calc))
            DIbp[i] = DIbp_calc
            DIec[i] = 1 - DIbp[i]
            Dnote[i] = 'ci' # manually calculated intensity
        else:
            print('For {}, detected high Q ({:.2g} MeV) decay with suspiciously low I_B+ ({:.2g}%); I_B+ manually set to 100%'.format(Dparent[i],DQ[i],100*DIbp[i]))
            DIbp[i] = 1.0
            DIec[i] = 0.0
            Dnote[i] = 'si' # manually set intensity

# Now, normalize all B+/EC ratios to 1
for i in range(len(Dparent)):
    #total_BR = br
    total_BR = DIbp[i] + DIec[i]
    
    if total_BR == 0:
        if calc_missing_I_from_Q:
            DIbp[i] = calculate_Ibp_from_Q_and_A(DQ[i],int(Dparent[i][2:5]))
            DIec[i] = 1 - DIbp[i]
            print('Encountered 0 total branching ratio for',Dparent[i],'so I_bp was manually calculated to be {:g}% from Q ({:4.2g} MeV)'.format(100*DIbp[i],DQ[i]))
            Dnote[i] = 'ci'
        else:
            print('Encountered 0 total branching ratio for',Dparent[i])
            Dnote[i] = '??'
    else:
        DIbp[i] = DIbp[i]/total_BR
        DIec[i] = DIec[i]/total_BR


# Insert calculated intensities
#for i in range(len(P_name)):
#    if P_name[i] not in iso_list:
#        print(P_name[i])





# Finally, compose and save DCHAIN ec_lib
ectxt = ''
for i in range(len(Dparent)):
    ectxt += ' {}  {:10.4E}  {:10.4E}  {}  -{:10.4E}\n'.format(Dparent[i],DIbp[i],DIec[i],Dnote[i],DQ[i])

ectxt = ectxt.replace('0.0000E+00','          ')

#print(ectxt)

# Save text file
f2 = open(base_projectdir_path+r'DCHAIN_data_files\ENSDF_ec_lib',"w+")
f2.write(ectxt)
f2.close() 

#sys.exit()
    
print("\nDone.   ({:0.2f} seconds elapsed)".format(time.time()-start))  
    