'''
Created on May 15, 2019

@author: Hunter
'''
'''
MF=8
MT=457
RIS
'''

import numpy as np
import os
import sys
import matplotlib.pyplot as plt
import time
import re

# Functions


'''
Functions for parsing ENDF files from the pyENDF6 library
https://github.com/DavidWalz/pyENDF6
'''

slices = {
    'MAT': slice(66, 70),
    'MF': slice(70, 72),
    'MT': slice(72, 75),
    'line': slice(75, 80),
    'content': slice(0, 66),
    'data': (slice(0, 11), slice(11, 22), slice(22, 33), slice(33, 44), slice(44, 55), slice(55, 66))}


def read_float(v):
    """
    Convert ENDF6 string to float
    """
    if v.strip() == '':
        return 0.
    try:
        return float(v)
    except ValueError:
        # ENDF6 may omit the e for exponent
        return float(v[0] + v[1:].replace('+', 'e+').replace('-', 'e-'))  # don't replace leading negative sign


def read_line(l):
    """Read first 6*11 characters of a line as floats"""
    return [read_float(l[s]) for s in slices['data']]


def read_table(lines):
    """
    Parse tabulated data in a section
    https://t2.lanl.gov/nis/endf/intro07.html
    https://t2.lanl.gov/nis/endf/intro08.html
    https://t2.lanl.gov/nis/endf/intro09.html
    """
    # header line 1: (100*Z+A), mass in [m_neutron]
    # [MAT, 3, MT/ ZA, AWR, 0, 0, 0, 0] HEAD

    # header line 2: Q-value and some counts
    # [MAT, 3, MT/ QM, QI, 0, LR, NR, NP/ EINT/ S(E)] TAB1
    f = read_line(lines[1])
    nS = int(f[4])  # number of interpolation sections
    nP = int(f[5])  # number of data points

    # header line 3: interpolation information
    # [MAT, 3, 0/ 0.0, 0.0, 0, 0, 0, 0] SEND
    # 1   y is constant in x (constant, histogram)
    # 2   y is linear in x (linear-linear)
    # 3   y is linear in ln(x) (linear-log)
    # 4   ln(y) is linear in x (log-linear)
    # 5   ln(y) is linear in ln(x) (log-log)
    # 6   y obeys a Gamow charged-particle penetrability law

    # data lines
    x = []
    y = []
    for l in lines[3:]:
        f = read_line(l)
        x.append(f[0])
        y.append(f[1])
        x.append(f[2])
        y.append(f[3])
        x.append(f[4])
        y.append(f[5])
    return np.array(x[:nP]), np.array(y[:nP])


def find_file(lines, MF=1):
    """Locate and return a certain file"""
    v = [l[slices['MF']] for l in lines]
    n = len(v)
    cmpstr = '%2s' % MF       # search string
    i0 = v.index(cmpstr)            # first occurrence
    i1 = n - v[::-1].index(cmpstr)  # last occurrence
    return lines[i0: i1]


def find_section(lines, MF=3, MT=3):
    """Locate and return a certain section"""
    v = [l[70:75] for l in lines]
    n = len(v)
    cmpstr = '%2s%3s' % (MF, MT)       # search string
    i0 = v.index(cmpstr)            # first occurrence
    i1 = n - v[::-1].index(cmpstr)  # last occurrence
    return lines[i0: i1]


def list_content(lines):
    """Return set of unique tuples (MAT, MF, MT)"""
    s0 = slices['MAT']
    s1 = slices['MF']
    s2 = slices['MT']
    content = set(((int(l[s0]), int(l[s1]), int(l[s2])) for l in lines))

    # remove section delimiters
    for c in content.copy():
        if 0 in c:
            content.discard(c)
    return content



'''
Functions for parsing ENDF sections from Matsuda-san's script
 
They have been adapted to, rather than stepping through lines in an open file via
the readline() command that has been passed to the functions, instead be passed a 
list of lines and an index specifying the current location (line index).  In every
instance where there was previously a readline() statement, now the code just 
reads current line and advances the list index for the next call. 
'''

def text_read(linelist,li):
    """TEXT Records
            READ(LIB,10) HL,MAT,MF,MT,NS
        10  FORMAT(A66,I4,I2,I3,I5) """
    line = ""
    data = []

    line = linelist[li]
    li += 1
    mat = int(line[66:(66+4)])
    mf = int(line[70:(70+2)])
    mt = int(line[72:(72+3)])
    try: # sequence number NS may not be present in more modern ENDF files
        ns = int(line[75:(75+5)])
    except:
        ns = 0
    header = [mat, mf, mt, ns]
    data.append(header)
    data.append(line[0:66])
    return data, li

def float_conv(data000):
    data = ""

    try:
        data = float(data000)
        return data #, li
    except ValueError:
        for n in (reversed(list(range(len(data000))))):
            if  data000[n] == "+" or data000[n] == "-":
                data1 = data000[0:n] + "e" + data000[n:11]
                data = float(data1)
                return data

def cont_read(linelist,li):
    """CONT Records
            READ(LIB,10) C1,C2,L1,L2,N1,N2,MAT,MF,MT,NS
        10  FORMAT(2E11.0,4I11,I4,I2,I3,I5) """
    line = ""
    data = []

    line = linelist[li]
    li += 1
    mat = int(line[66:(66+4)])
    mf = int(line[70:(70+2)])
    mt = int(line[72:(72+3)])
    try: # sequence number NS may not be present in more modern ENDF files
        ns = int(line[75:(75+5)])
    except:
        ns = 0
    header = [mat, mf, mt, ns]
    data.append(header)

    for n in range(6):
        data1 = line[n*11:(n+1)*11]
        if n <= 1:
            if data1 == "           ":
                data.append("")
            else:
                data2 = float_conv(data1)
                data.append(float(data2))
        else:
            data.append(int(data1))

    return data, li

def list_read(linelist,li):
    """LIST Records
            READ(LIB,10) C1,C2,L1,L2,NPL,N2,MAT,MF,MT,NS
        10  FORMAT(2E11.0,4I11,I4,I2,I3,I5)
            READ(LIB,20) (B(N), N=1,NPL)
        20  FORMAT(6E11.0) """

    line = ""
    data = []
    npl = 0

    line = linelist[li]
    li += 1
    mat = int(line[66:(66+4)])
    mf = int(line[70:(70+2)])
    mt = int(line[72:(72+3)])
    try: # sequence number NS may not be present in more modern ENDF files
        ns = int(line[75:(75+5)])
    except:
        ns = 0
    header = [mat, mf, mt, ns]
    data.append(header)

    for n in range(6):
        data1 = line[n*11:(n+1)*11]
        if n <= 1:
            data2 = float_conv(data1)
            data.append(float(data2))
        else:
            data.append(int(data1))
            if n == 4:
                npl = int(data1)

    for m in range(npl):
        if m%6 == 0:
            line = linelist[li]
            li += 1

        data1 = line[(m%6)*11:(((m%6)+1)*11)]
        data2 = float_conv(data1)
        data.append(float(data2))

    return data, li

def tab1_read(linelist,li):
    """TAB1 Records
            READ(LIB,10) C1,C2,L1,L2,NR,NP,MAT,MF,MT,NS
        10  FORMAT(2E11.0,4I11,I4,I2,I3,I5)
            READ(LIB,20) (NBT(N),INT(N), N=1,NR)
        20  FORMAT(6I11)
            READ(LIB,30) (X(N),Y(N), N=1,NP)
        30  FORMAT(6E11.0) """
    line = ""
    data = []
    nr = 0
    np = 0

    line = linelist[li]
    li += 1
    mat = int(line[66:(66+4)])
    mf = int(line[70:(70+2)])
    mt = int(line[72:(72+3)])
    try: # sequence number NS may not be present in more modern ENDF files
        ns = int(line[75:(75+5)])
    except:
        ns = 0
    header = [mat, mf, mt, ns]
    data.append(header)

    for n in range(6):
        data1 = line[n*11:(n+1)*11]
        if n <= 1:
            data2 = float_conv(data1)
            data.append(float(data2))
        else:
            data.append(int(data1))
            if n == 4:
                nr = int(data1)
            if n == 5:
                np = int(data1)

    for m in range(nr*2):
        if m%6 == 0:
            line = linelist[li]
            li += 1
        data1 = line[(m%6)*11:((m%6)+1)*11]
        data.append(int(data1))

    for m in range(np*2):
        if m%6 == 0:
            line = linelist[li]
            li += 1
        data1 = line[(m%6)*11:((m%6)+1)*11]
        data2 = float_conv(data1)
        data.append(float(data2))

    return data, li

def tab2_read(linelist,li):
    """TAB2 Records
            READ(LIB,10) C1,C2,L1,L2,NR,NZ,MAT,MF,MT,NS
        10  FORMAT(2E11.0,4I11,I4,I2,I3,I5)
            READ(LIB,20) (NBT(N),INT(N), N=1,NR)
        20  FORMAT(6I11) """
    line = ""
    data = []
    nr = 0
    nz = 0

    line = linelist[li]
    li += 1
    mat = int(line[66:(66+4)])
    mf = int(line[70:(70+2)])
    mt = int(line[72:(72+3)])
    try: # sequence number NS may not be present in more modern ENDF files
        ns = int(line[75:(75+5)])
    except:
        ns = 0
    header = [mat, mf, mt, ns]
    data.append(header)

    for n in range(6):
        data1 = line[n*11:(n+1)*11]
        if n <= 1:
            data2 = float_conv(data1)
            data.append(float(data2))
        else:
            data.append(int(data1))
            if n == 4:
                nr = int(data1)
            if n == 5:
                nz = int(data1)

    for m in range(nr*2):
        if m%6 == 0:
            line = linelist[li]
            li += 1
        data1 = line[(m%6)*11:((m%6)+1)*11]
        data.append(int(data1))

    return data, li


'''
My own functions
'''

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
ENDF_decay_folder_path = base_projectdir_path + r"ENDF-to-DCHAIN_decay_library_conversion\ENDF-formatted_libraries\\"

#ENDF_library_folder_name = r'jendl-ddf-2015\\'
#informal_lib_name = 'JENDL-DDF'
ENDF_library_folder_name = r'ENDF-B-VIIIp0_decay\\'
informal_lib_name = 'ENDFB-VIII0'

ENDF_folder_path = ENDF_decay_folder_path + ENDF_library_folder_name

print('Parsing files...     ({:0.2f} seconds elapsed)'.format(time.time()-start))


'''
# There are several approaches in which this data can be gathered, and the variable below
# controls which approach is to be used.  The possible modes are:
#   search_mode = 'annihilation_gammas' - B+ intensity is simply half of the annihilation photon intensity
#   search_mode = 'positron_events' - B+ intensity is the sum of all produced positron intensities
'''
modes_list = ['annihilation_gammas','positron_events']
search_mode = modes_list[0] # ['annihilation_gammas','positron_events']

in_debug_mode = False
exclude_positrons_under_1022keV = True
calc_missing_I_from_Q = True

fi_IBp = 1 # 0 = old function, 1 = new function
IBp_function_names = ['original','new_v1']
IBp_functions = ['original','new']
IBp_function_to_use = IBp_functions[fi_IBp]


intensity_fractional_error_threshold = 0.90 # intensities with fractional uncertainties greater than this will be ignored/excluded

# decay modes of interest: B+/EC decays
rtyp_of_interest = [2.0,2.2,2.4,2.7,2.77] # decay modes of interest: B+/EC decays

if search_mode == 'annihilation_gammas':
    # decay radiation of interest: 511 keV annihilation gamma radiation 
    styp_of_interest = [9.0] # decay radiation of interest: 511 keV annihilation gamma radiation
elif search_mode == 'positron_events':
    # decay radiation of interest: positrons 
    styp_of_interest = [2.0] # decay radiation of interest: positrons

files_to_skip = ['000_n_001.jddf15','dec-000_Nn_001.endf']


fd_of_interest = 0 # discrete spectrum normalization factor (absolute intensity / relative intensity) for decay radiation type of interest in decay mode of interest

EC_isotopes = []
EC_total_branching_ratios = []
EC_positron_intensities = [] # B+ intensity ~= 0.5* annihilation gamma intensity
EC_Q_values = [] # MeV
Dnote = []

found_necessary_intensity_info = []

print('Note: in {} mode to find EC/B+ information'.format(search_mode))

files_list = os.listdir(ENDF_folder_path)
files_list.sort()

for file in files_list:
    #print(file)
    if in_debug_mode:
        # for testing, manually overwrite file
        #file = '021_Sc_043.jddf15'
        #file = '027_Co_055.jddf15'
        file = '027_Co_056.jddf15'
        #file = '020_Ca_041.jddf15'
        #file = '012_Mg_020.jddf15'
        #file = '014_Si_026.jddf15'
        #file = '006_C_009.jddf15'
        #file = '017_Cl_034m.jddf15'
        #file = '025_Mn_050.jddf15'
    
    fpath = (ENDF_folder_path+file)
    #print(fpath)
    
    f = open(fpath)
    lines = f.readlines()
    f.close()
    
    # Get isotope identity (this is, in principle, in the filename too, but might as well get it from the actual line)
    # TEXT (first line)
    line = lines[5]
    zzz = int(line[0:3])
    ccc = line[4] + line[5].lower()
    aaa = int(line[7:10])
    mmm = line[10].lower()
    #alab = line[11:22]
    #edate = line[22:32]
    #auth = line[33:66]
    dname = '{:2}{:>3}{:1}'.format(ccc,str(aaa),mmm) # DCHAIN-formatted name string
    if in_debug_mode: print(dname)
    
    # Now look into decay info in MF=8, MT=457
    try:
        sec = find_section(lines, MF=8, MT=457)  # list of lines in 8457 record
    except:
        # Stable nucleus
        #print(dname,'- Stable')
        continue
    #print(sec)
    
    
    
    # General information about the material
    # HEAD
    za, awr, lis, liso, nst, nsp = read_line(sec[0]) # 1000Z+A, mass in neutron masses, state (0=ground, 1=1st excited, etc.), isomeric state (0=ground, 1=1st isomer, etc.), nuclear stability (0=radioactive, 1=stable), total number of radiation types (STYP) for which spectral information is given (may be 0)
    
    '''
    if li == 1:
        t12_sec, dt12 = vals[:2] # half life in seconds and error
        NC = vals[4]/2 # Total number of decay energies (eV) given (NC = 3 or 17)
    '''
    
    
    ri_list = []
    
    
    li = 0
    while li < (len(sec)): # Sequence number NS (last column in ENDF file) = li + 1
        NS = li+1
        line = sec[li]
        vals = read_line(line)
        
        data, li = text_read(sec,li)
        za = float(float_conv(data[1][0*11:(0+1)*11])) 
        # awr = float(float_conv(data[1][1*11:(1+1)*11]))
        lis = int(data[1][2*11:(2+1)*11])
        liso = int(data[1][3*11:(3+1)*11])
        nst = int(data[1][4*11:(4+1)*11])
        # print "  NST = %d" % nst
        nsp = int(data[1][5*11:(5+1)*11])
        # print "  NSP = %d" % nsp
        
        # Radioactive nuclide:
        if int(nst) == 0:
            deng = []
            ddeng = []
            # Half life:
            data, li = list_read(sec,li)
            thalf = float(data[1])
            dthlf = float(data[2])
            nc = int(data[5])
            for m in range(nc):
                if m%2 == 0:
                    deng.append(float(data[6+m+1]))
                else:
                    ddeng.append(float(data[6+m+1]))

            # Spin, parity, and ... (mode of decay, Q-value, fraction)
            data, li = list_read(sec,li)
            spi = float(data[1])
            par = float(data[2])
            # ndk = int(data[5])
            ndk = int(data[6]) # = data[5]/6

            # Mode of decay
            rtyp = []
            rfs = []
            q = []
            dq = []
            br = []
            dbr = []
            for m in range(ndk):
                #print(data)
                rtyp.append(float(data[(m+1)*6+1]))
                rfs.append(float(data[(m+1)*6+2]))
                q.append(float(data[(m+1)*6+3]))
                dq.append(float(data[(m+1)*6+4]))
                br.append(float(data[(m+1)*6+5]))
                dbr.append(float(data[(m+1)*6+6]))
                
            #print(rtyp)
            #print(br)
            #print(q)
            

            # Subsection (decay energy, and  ...)
            styp = []
            lcon = []
            ner = []
            fd = []
            dfd = []
            erav = []
            derav = []
            fc = []
            dfc = []
            # print "  NSP: %d#" % nsp

            er = []
            der = []
            rrtyp = []
            ttyp = []
            ri = []
            dri = []
            ris = []
            dris = []
            # ricc = []; dricc = []; rick = []; drick = []; ricl = []; dricl = []
            for n in range(nsp):
                data, li = list_read(sec,li)
                styp_now = float(data[2])
                styp.append(styp_now)
                lcon_now = int(data[3])
                lcon.append(lcon_now)
                ner_now = int(data[6])
                ner.append(ner_now)

                fd.append(float(data[7]))
                dfd.append(float(data[8]))
                erav.append(float(data[9]))
                derav.append(float(data[10]))
                fc.append(float(data[11]))
                dfc.append(float(data[12]))
                
                if styp_now in styp_of_interest: # if in decay radiation of interest, save normalization constant
                    fd_of_interest = float(data[7])

                # LCON /= 1 (discrete spectrum)
                if lcon_now != 1:
                    
                    for m in range(ner_now):
                        data, li = list_read(sec,li)
                        # for gamma-rays
                        if styp_now in styp_of_interest: # This entry involves the decay radiation of interest
                            er.append(float(data[1]))
                            der.append(float(data[2]))
                            # nt.append(int(data[5]))
                            nt_now = int(data[5])

                            rrtyp.append(float(data[6+1]))
                            ttyp.append(float(data[6+2]))
                            ri.append(float(data[6+3]))
                            dri.append(float(data[6+4]))
                            if search_mode == 'positron_events':
                                ris.append(float(data[6+5]))
                                dris.append(float(data[6+6]))
                            # ricc.append(float(data[6+7]))
                            # dricc.append(float(data[6+8]))
                            # rick.append(float(data[6+9]))
                            # drick.append(float(data[6+10]))
                            # ricl.append(float(data[6+11]))
                            # dricl.append(float(data[6+12]))

                        # the others
                        else:
                            pass

                # LCON /= 0 (continuous spectrum)
                if lcon_now != 0:
                    data, li = tab1_read(sec,li)
                    rrtyp = []
                    eint = []
                    rp = []
                    rrtyp_now = float(data[1])
                    rrtyp.append(rrtyp_now)
                    lcov_now = int(data[4])
                    nr_now = int(data[5])
                    np_now = int(data[6])

                    for m in range(nr_now*2):
                        # for gamma-rays
                        if rrtyp_now == 0.0:
                            print("  Continuous spectrum: %s")# % file2)
                            eint.append(int(data[6+1+m]))

                    for m in range(np_now*2):
                        if rrtyp_now == 0.0:
                            rp.append(float(data[6+nr_now+1+m]))

                    # LCOV = 1 (covariance data)
                    # if lcov_now != 0 and lcon_now != 0:
                    if lcov_now != 0:
                        data, li = list_read(sec,li)
                        if rrtyp_now == 0.0:
                            print("  Covariance data: %s")# % file2)
                        # ek = []; fk = [] 
                        # lb_now = int(data[4])
                        # npp_now = int(data[5])
                        # for m in range(npp_now*2):
                        #     if m%2 == 0:
                        #         ek.append(float(data[6+m+1]))
                        #     else:
                        #         fk.append(float(data[6+m+1]))
                        
        # Stable nuclide:
        elif int(nst) == 1:
            data, li = list_read(sec,li)
            # Spin, parity, and ... (mode of decay, Q-value, fraction)
            data, li = list_read(sec,li)
            spi = float(data[1])
            par = float(data[2])

        ri_list.append(ri)
        
        if len(sec) != li:
            print('li at {} of {} lines, need more iteration'.format(str(li),str(len(sec))))
            
    
    
    
    
    
    # See if file contains decay modes of interest; skip if not
    file_contains_BpEC_decay = False
    for rtii in range(len(rtyp)):
        if rtyp[rtii] in rtyp_of_interest:
            file_contains_BpEC_decay = True   
    if not file_contains_BpEC_decay: continue
    
    #print(styp)
    
    
    
    # Get Q and branching ratio of desired decay mode, prioritizing normal B+/EC decay
    #print(rtyp, br, q)
    #print(fd, fd_of_interest)
    #print(rtyp)
    #decay_vals_not_found = True
    #dmoii = 0 # decay mode of interest index
    
    running_br = 0
    running_q = 0
    
    for dmoii in range(len(rtyp_of_interest)):
        dmi = rtyp_of_interest[dmoii] # decay mode index
        if dmi in rtyp:
            #rtypi = find(dmi, rtyp) # Note: this will return None if decay not found, triggering except when index of 'None' is referred to in list
            #print(np.array(rtyp)[np.array(rtyp)==dmi])
            #br_ec = br[rtypi]
            #q_ec = q[rtypi]
            br_ec_vals = np.array(br)[np.array(rtyp)==dmi]
            q_ec_vals = np.array(q)[np.array(rtyp)==dmi]
            running_br += np.sum(br_ec_vals)
            running_q += np.sum(q_ec_vals*br_ec_vals)
            #decay_vals_not_found = False
        else:
            #dmoii += 1
            if dmoii >= len(rtyp_of_interest):
                #decay_vals_not_found = False
                print("No B+/EC decay in this file?")
                sys.exit()
    
    br_ec = running_br
    q_ec = running_q/running_br
    
    if search_mode == 'annihilation_gammas':
        # Get 511 keV annihilation photon intensity   
        # First find index in list
        agi = find(511000,er) # annihilation gamma index
        if agi == None:
            # 100 % EC decay
            I_Bp = 0.0
        else:
            I_Bp = 0.5*ri[agi]*fd_of_interest*(1/br_ec)
        #print(agi, er[agi], ri[agi], fd_of_interest, br_ec, q_ec/1e6)
    
    elif search_mode == 'positron_events':
        I_Bp = 0.0
        subtract_from_I_Bp = 0.0
        for j in range(len(ris)):
            #if ttyp[j] != 1.0: continue # only allowed decays, exclude forbidden (TYPE = 2.0 and 3.0)
            if q_ec < 1.022e6: continue # save a lot of headache by just skipping decays where B+ is not energetically possible
            if ris[j] != 0.0:
                if dris[j]/ris[j] > intensity_fractional_error_threshold : continue # skip values which appear statistically suspect
            if exclude_positrons_under_1022keV and er[j] < 1.022e6:  # skip erroneously listed positrons below B+ decay threshold energy\
                subtract_from_I_Bp += ris[j]*fd_of_interest*(1/br_ec)
            I_Bp += ris[j]*fd_of_interest*(1/br_ec)
        I_Bp = I_Bp - subtract_from_I_Bp
            
    if search_mode == 'positron_events' and exclude_positrons_under_1022keV and (subtract_from_I_Bp > 0.05): # greater than 5% difference  ; or sum(ris)*fd_of_interest*(1/br_ec) > 1):
        print('For {}, found energetically impossible B+ decays. They have been removed, reducing I_Bp from {:g}% to {:g}%'.format(dname,100*(I_Bp+subtract_from_I_Bp),100*I_Bp))
    
    if q_ec > 10.0e6 and I_Bp < 0.95: # specified in DCHAIN 1999 document, above 10 MeV say only B+ occurs, no EC
        print('For {}, detected high Q ({:.2g} MeV) decay with suspiciously low I_B+ ({:.2g}%); I_B+ manually set to 100%'.format(dname,q_ec/1e6,100*I_Bp))
        I_Bp = 1.0
    
    
    EC_isotopes.append(dname)
    EC_total_branching_ratios.append(br_ec) # EC/B+ decay mode branching ratio
    EC_positron_intensities.append(I_Bp) # B+ intensity ~= 0.5* annihilation gamma intensity
    EC_Q_values.append(q_ec/1e6) # MeV
    Dnote.append('  ')
    
    if len(ri) == 0:
        found_necessary_intensity_info.append(False)
        
        if not calc_missing_I_from_Q: 
            pstr_mid = 'therefore leaving info blank, allowing DCHAIN to guess intensities'
        else:
            pstr_mid = 'will calculate them later'
        print('For {}, detected no intensity information, {} from Q ({:.2g} MeV)'.format(dname,pstr_mid,q_ec/1e6))
    
    elif 2.0 not in styp and search_mode == 'annihilation_gammas':
        found_necessary_intensity_info.append(False)
        
        if not calc_missing_I_from_Q: 
            pstr_mid = ' and therefore are left blank, allowing DCHAIN to guess intensities'
        else:
            pstr_mid = '. Intensities will be calculated later'
        print('For {}, no B+ radiation was listed, so annihilation results likely cannot be trusted{} from Q ({:.2g} MeV)'.format(dname,pstr_mid,q_ec/1e6))
    
    else:
        found_necessary_intensity_info.append(True)
    
    
    
    
    
    if in_debug_mode: print(fd_of_interest, br_ec, q_ec/1e6)
    
    
    
    
    if len(ri) != 0 and in_debug_mode:
        #print(fd)
        
        print('\n{}'.format(dname),'\t',sum(ris), sum(ri),'total percent B+, individual values:',ris, ri)
        if exclude_positrons_under_1022keV and I_Bp != sum(ris):
            print('\tDue to excluding energetically impossible B+ decays, new I_Bp = {:g}%'.format(100*I_Bp))
        
        print('decay modes:',rtyp)
        print('branching ratios:',br)
        print('\nDecay radiation information:')
        # Diagnostic print table
        listnames_str = ['rrtyp','ttyp','ris','dris','ri','dri','er']
        pstr = '{:>6}      '.format('#')
        for tempi in range(len(ris)):
            pstr += '{:10}  '.format(str(tempi+1))
        pstr += ' {:10}\n'.format('sum')
        linsi = 0
        for listname in [rrtyp,ttyp,ris,dris,ri,dri,er]:
            pstr += '{:>6}  '.format(listnames_str[linsi])
            for lini in range(len(listname)):
                pstr += '{:10.4g}  '.format(listname[lini])
            if 'ris' == listnames_str[linsi] or 'ri' == listnames_str[linsi]: pstr += '{:10.4g}  '.format(sum(listname))
            pstr += '\n'
            linsi += 1
            
        print(pstr)
        
        #print(ttyp)
        #print(ris)
        #print(dris)
        #print(ri)
        #print(dri)
        #print(er)
        
        
    if len(ri_list)>1:
        print('Instance of multiple passes found!')
        print(ri_list)
        
    if in_debug_mode: break    

# Make adjustments/notes as needed

# First, force percentages over 100% to be set to 100%
if search_mode == 'annihilation_gammas' or search_mode == 'positron_events':
    for i in range(len(EC_isotopes)):
        if EC_positron_intensities[i] > 1.0:
            print('For {}, too high positron intensity of I_Bp = {:g}% has been manually set to 100%'.format(EC_isotopes[i],100*EC_positron_intensities[i]))
            EC_positron_intensities[i] = 1.0
            Dnote[i] = 'gt'




# now assemble text file of EC database
ectxt = ''
for i in range(len(EC_isotopes)):
    I_EC = 1 - EC_positron_intensities[i]
    if found_necessary_intensity_info[i]:
        ectxt += ' {}  {:10.4E}  {:10.4E}  {}  -{:10.4E}\n'.format(EC_isotopes[i],EC_positron_intensities[i],I_EC,Dnote[i],EC_Q_values[i])
    elif calc_missing_I_from_Q:
        A = int(EC_isotopes[i][2:5])
        I_Bp_from_Q = calculate_Ibp_from_Q_and_A(EC_Q_values[i], A)
        I_EC_from_Q = 1 - I_Bp_from_Q
        Dnote[i] = 'ci'
        ectxt += ' {}  {:10.4E}  {:10.4E}  {}  -{:10.4E}\n'.format(EC_isotopes[i],I_Bp_from_Q,I_EC_from_Q,Dnote[i],EC_Q_values[i])
        print('For {}, calculated missing intensities from Q ({:4.2g} MeV) and A ({:3g}): I_Bp = {:g}%'.format(EC_isotopes[i],EC_Q_values[i],A,100*I_Bp_from_Q))
    else:
        Dnote[i] = 'I?'
        ectxt += ' {}  {}  {}  {}  -{:10.4E}\n'.format(EC_isotopes[i],'          ','          ',Dnote[i],EC_Q_values[i])

ectxt = ectxt.replace('0.0000E+00','          ')

#print(ectxt)
if search_mode == 'annihilation_gammas':
    fname_extra = '-from_annihilation_gammas'
elif search_mode == 'positron_events':
    fname_extra = '-from_positron_events'


# Save text file
fname = informal_lib_name + '_ec_lib' +fname_extra
f2 = open(base_projectdir_path+r'DCHAIN_data_files\\'+fname,"w+")
f2.write(ectxt)
f2.close() 


print("\nDone.   ({:0.2f} seconds elapsed)".format(time.time()-start))