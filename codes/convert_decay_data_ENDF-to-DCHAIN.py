'''
Created on May 13, 2019

@author: Hunter
'''

'''
This script was originally written by Matsuda-san in Python 2.7 syntax.

This is simply a rewrite of it in Python 3.

However, to save me a lot of energy, I have kept this code's function identical.
Thus, rather than writing the code's output to a file, it is simply printed to the terminal.
To put the output into a file, execute this script on the command line as:
python convert_decay_data_ENDF-to-DCHAIN.py > OUTPUT_FILENAME
'''


import os
import sys


use_command_line_specification_of_ENDF_directory = True

if use_command_line_specification_of_ENDF_directory:
    # Path to directory above folder of ENDF files
    work_dir = os.getcwd() 
    #os.getcwd()
    directory_of_ENDF_files = sys.argv[1] # command line
    # Join path with name of directory of ENDF files
    pathA = os.path.join(work_dir,directory_of_ENDF_files+"\\")
else:
    # Path to directory above folder of ENDF files
    work_dir = r'C:\work\JAEA_postdoc\Induced_Activity_Project\DCHAIN_data_formatting\ENDF-to-DCHAIN_decay_library_conversion\ENDF-formatted_libraries\\' #os.getcwd()
    # Join path with name of directory of ENDF files
    #pathA = os.path.join(work_dir,"jendl-ddf-2015_test\\")
    pathA = os.path.join(work_dir,"ENDF-B-VIIIp0_decay\\")

if 'JENDL' in pathA:
    reference = 'JENDL/DDF-2015'
elif 'ENDF' in pathA:
    reference = 'ENDF/B-VIII.0 '
else:
    reference = 'unknown source'


def text_read(file000):
    """TEXT Records
            READ(LIB,10) HL,MAT,MF,MT,NS
        10  FORMAT(A66,I4,I2,I3,I5) """
    line = ""
    data = []

    line = file000.readline()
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
    return data

def float_conv(data000):
    data = ""

    try:
        data = float(data000)
        return data
    except ValueError:
        for n in (reversed(list(range(len(data000))))):
            if  data000[n] == "+" or data000[n] == "-":
                data1 = data000[0:n] + "e" + data000[n:11]
                data = float(data1)
                return data

def cont_read(file000):
    """CONT Records
            READ(LIB,10) C1,C2,L1,L2,N1,N2,MAT,MF,MT,NS
        10  FORMAT(2E11.0,4I11,I4,I2,I3,I5) """
    line = ""
    data = []

    line = file000.readline()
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

    return data

def list_read(file000):
    """LIST Records
            READ(LIB,10) C1,C2,L1,L2,NPL,N2,MAT,MF,MT,NS
        10  FORMAT(2E11.0,4I11,I4,I2,I3,I5)
            READ(LIB,20) (B(N), N=1,NPL)
        20  FORMAT(6E11.0) """

    line = ""
    data = []
    npl = 0

    line = file000.readline()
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
            line = file000.readline()

        data1 = line[(m%6)*11:(((m%6)+1)*11)]
        data2 = float_conv(data1)
        data.append(float(data2))

    return data

def tab1_read(file000):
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

    line = file000.readline()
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
            line = file000.readline()
        data1 = line[(m%6)*11:((m%6)+1)*11]
        data.append(int(data1))

    for m in range(np*2):
        if m%6 == 0:
            line = file000.readline()
        data1 = line[(m%6)*11:((m%6)+1)*11]
        data2 = float_conv(data1)
        data.append(float(data2))

    return data

def tab2_read(file000):
    """TAB2 Records
            READ(LIB,10) C1,C2,L1,L2,NR,NZ,MAT,MF,MT,NS
        10  FORMAT(2E11.0,4I11,I4,I2,I3,I5)
            READ(LIB,20) (NBT(N),INT(N), N=1,NR)
        20  FORMAT(6I11) """
    line = ""
    data = []
    nr = 0
    nz = 0

    line = file000.readline()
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
            line = file000.readline()
        data1 = line[(m%6)*11:((m%6)+1)*11]
        data.append(int(data1))

    return data


# File 1 (MF=1, MT=451): General information
def file_1_read(file000):
    data = []

  # Comment:
    data = text_read(file000)
#   print "Comment: %s#" % data[1].rstrip()

  # HEAD(=CONT)
    data = cont_read(file000)
    za = float(data[1])
    awr = float(data[2])
    lrp = int(data[3])
    lfi = int(data[4])
    nlib = int(data[5])
    nmod = int(data[6])

  # CONT
    data = cont_read(file000)
    elis = float(data[1])
    sta = float(data[2])
    lis = int(data[3])
    liso = int(data[4])
    nfor = int(data[6])

  # CONT
    data = cont_read(file000)
    awi = float(data[1])
    emax = float(data[2])
    lrel = int(data[3])
    nsub = int(data[5])
    nver = int(data[6])

  # CONT
    data = cont_read(file000)
    temp = float(data[1])
    ldrv = int(data[3])
    nwd = int(data[5])
    nxc = int(data[6])

    for m in range(int(nwd)):
        line = file000.readline()
        if m == 0:
          # TEXT (first line)
            zzz = int(line[0:3])
            ccc = line[4:6]
            aaa = int(line[7:10])
            mmm = line[10:11]
            alab = line[11:22]
            edate = line[22:32]
            auth = line[33:66]
        elif m == 1:
          # TEXT (second line)
            ref = line[1:22]
            ddate = line[22:32]
            rdate = line[33:43]
            endate = line[55:63]
        else:
            pass

    mfs = []
    mts = []
    dline = []
  # CONT
    for m in range(int(nxc)): 
        data = cont_read(file000)
        mfs.append(int(data[3]))
        mts.append(int(data[4]))
        dline.append(int(data[5]))

  # SEND
    data = text_read(file000)
#   print "MF = %3d, MT = %3d" % (data[0][1], data[0][2])
    if int(data[0][1]) == 1 and data[0][2] == 0:
#       print "  ... SEND"
        pass

    file000.readline()

    return za, awr, nlib, nmod, elis, sta, zzz, ccc, aaa, mmm, edate, auth


# WRITE DECAY DATA and ... for dchain format
def write_file_8(za, awr, nlib, nmod, elis, sta, zzz, ccc, aaa, mmm, \
                 edate, auth, rtyp, q, br, thalf, styp, erav, nsp, ndk, \
                 spi, rfs, ner, er, ri, fd, deng):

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

  # First record (basic data)
    ccc = elms[int(zzz)]
    if    mmm == "M" or mmm == "m":
         mmm = "m"
    elif  mmm == "N" or mmm == "n":
        mmm = "n"

    sumq = 0.0
    n = 0
    for rn in rtyp:
        sumq += ((q[n]*br[n])/1.0e+06)
        n += 1

  # print thalf
    if    thalf == 0.0:
        thf = "stable"
    elif  thalf < 1.0e-06:
        thf = str('{:11.4e}'.format(thalf)) + "s"
    elif  thalf < 1.0e-03 and thalf >= 1.0e-06:
        thf = str('{:3.3f}'.format(thalf*1.0e+06)) + "us"
    elif  thalf < 1.0e+00 and thalf >= 1.0e-03:
        thf = str('{:3.3f}'.format(thalf*1.0e+03)) + "ms"
    elif  thalf < 1.0e+02 and thalf >= 1.0e+00:
        thf = str('{:3.3f}'.format(thalf*1.0)) + "s"
    elif  thalf < 6.0e+03 and thalf >= 1.0e+02:
        thf = str('{:3.3f}'.format(thalf/60.0)) + "m"
    elif  thalf < 1.0e+05 and thalf >= 6.0e+03:
        thf = str('{:3.3f}'.format(thalf/60.0/60.0)) + "h"
    elif  thalf < 1.0e+07 and thalf >= 1.0e+05:
        thf = str('{:3.3f}'.format(thalf/60.0/60.0/24.0)) + "d"
    elif  thalf < 3.0e+09 and thalf >= 1.0e+07:
        thf = str('{:3.3f}'.format(thalf/60.0/60.0/24.0/365.26)) + "y"
    elif                      thalf >= 3.0e+09:
        thf = str('{:11.4e}'.format(thalf/60.0/60.0/24.0/365.26)) + "y"
  # print "#%12s#" % thf

    print("%% %2s%3d%1s%12.5E%12.5E%14.7E%12.5E%12s" % \
          (ccc,aaa,mmm,za,awr,thalf,sumq,thf))

  # Second record (reference)
    print(reference+"    %-54s15/11/02" % (edate+" "+auth))

  # Third record (Decay mode ...)
    eaa = 0.0
    ebb = 0.0
    egg = 0.0

  # n = 0
  # for rn in styp:
  #     if    rn == 0.0 or rn == 9.0:
  #         egg += erav[n]/1.0e+06
  #     elif  rn == 1.0 or rn == 2.0 or rn == 8.0:
  #         ebb += erav[n]/1.0e+06
  #     elif  rn == 4.0:
  #         eaa += erav[n]/1.0e+06
  #     else:
  #         print "  else in 3rd record -- Stype: %e" % rn
  #         pass
  #     n += 1

    for m in range(len(deng)):
        if    m ==0:
          # E_LP (Ave. enrg. of all light particles.)
            ebb = deng[m]/1.0e+06
        elif  m ==1:
          # E_EM (Ave. enrg. of all electromagnetic radiation.)
            egg = deng[m]/1.0e+06
        elif  m ==2:
          # E_HP (Ave. enrg. of all heavy particles.)
            eaa = deng[m]/1.0e+06
        else:
            pass

    n = 0
    nsp_now = 0
    for rn in styp:
      # for gamma-rays
        if rn == 0.0:
            nsp_now = 1
            break
        n += 1

    print("%6d%6d%6d%12.5E%12.5E%12.5E%12.5E" % \
          (ndk,nsp_now,0,ebb,egg,eaa,spi))
    #                 ^^^ <- lgam
                           # LGAM: Flag for fission yield (usually 0.)

  # Fourth record (x NDK)
    n = 0
    for rn in rtyp:

      # if    rn == 0.0 or rn == 9.0:
      #     pass
      # elif  rn == 1.0 or rn == 2.0 or rn == 3.0 or rn == 4.0 or \
      #       rn == 7.0 or rn == 8.0 or rn == 9.0:
      #     for m in range(105):
      #         if elms[m] == ccc:
      #             break
      # else:
      #     print "  Irregular number in 4th record -- Rtype: %e" % rn

        if rn == 0.0 or rn == 9.0:
          # gamma-ray or X-ray
            c_new = elms[int(zzz)]
            a_new = '{:>3s}'.format(str(aaa))
        elif rn == 1.0 or rn == 8.0:
          # beta decay or electron emission (Auger electron or ...)
            c_new = elms[int(zzz)+1]
            a_new = '{:>3s}'.format(str(aaa))
        elif rn == 1.1:
          # beta decay followed by electron emission
          # print "Check rtype = 1.1"
            c_new = elms[int(zzz)+2]
            a_new = '{:>3s}'.format(str(aaa))
        elif rn == 1.4:
          # beta decay followed by alpha emission
          # print "Check rtype = 1.4"
            c_new = elms[int(zzz)-1]
            a_new = '{:>3s}'.format(str(aaa-4))
        elif rn == 1.5:
          # beta decay followed by neutron emission
          # print "Check rtype = 1.5"
            c_new = elms[int(zzz)+1]
            a_new = '{:>3s}'.format(str(aaa-1))
        elif rn == 1.55:
          # beta decay followed by neutron emission X 2
          # print "Check rtype = 1.55"
            c_new = elms[int(zzz)+1]
            a_new = '{:>3s}'.format(str(aaa-2))
        elif rn == 2.0:
          # electron capture and/or positron emission
            c_new = elms[int(zzz)-1]
            a_new = '{:>3s}'.format(str(aaa))
        elif rn == 2.2:
          # positron emission followed by positron emission
          # print "Check rtype = 2.2"
            c_new = elms[int(zzz)-2]
            a_new = '{:>3s}'.format(str(aaa))
        elif rn == 2.4:
          # positron emission followed by alpha emission
          # print "Check rtype = 2.4"
            c_new = elms[int(zzz)-3]
            a_new = '{:>3s}'.format(str(aaa-4))
        elif rn == 2.7:
          # positron emission followed by proton emission
          # print "Check rtype = 2.7"
            c_new = elms[int(zzz)-2]
            a_new = '{:>3s}'.format(str(aaa-1))
        elif rn == 2.77:
          # positron emission followed by proton emission
          # print "Check rtype = 2.77"
            c_new = elms[int(zzz)-3]
            a_new = '{:>3s}'.format(str(aaa-2))
        elif rn == 3.0:
          # IT (Isomeric transition)
          # print "Check rtype = 3.0"
            c_new = elms[int(zzz)]
            a_new = '{:>3s}'.format(str(aaa))
          #         mmm <- rfs[n]
        elif rn == 4.0:
          # alpha decay
            c_new = elms[int(zzz)-2]
            a_new = '{:>3s}'.format(str(aaa-4))
        elif rn == 5.0:
          # neutron emission
            c_new = elms[int(zzz)]
            a_new = '{:>3s}'.format(str(aaa-1))
        elif rn == 6.0:
          # spontaneous fission
          # print "Check rtype = 6.0"
            c_new = "  "
            a_new = "   "
        elif rn == 7.0:
          # proton emission
            c_new = elms[int(zzz)-1]
            a_new = '{:>3s}'.format(str(aaa-1))
        elif rn == 7.7:
          # proton emission X 2
          # print "Check rtype = 7.7"
            c_new = elms[int(zzz)-2]
            a_new = '{:>3s}'.format(str(aaa-2))
        else:
          # print "  Irregular number in 4th record -- Rtype: %e" % rn
            c_new = "  "
            a_new = "   "
            pass

        if rfs[n] == 0.0:
            nucld = c_new + a_new + " "
        elif rfs[n] == 1.0:
            nucld = c_new + a_new + "m"
        elif rfs[n] == 2.0:
            nucld = c_new + a_new + "n"
        else:
            pass

        print("%12.2f%12.5E%12.5E      %-6s" % \
              (rn,(q[n]/1.0e+06),br[n],nucld))
        n += 1

  # Fifth record (Information of gamma-rays)
    if int(nsp) != 0:
        n = 0
        for rn in styp:
          # for gamma-rays
            if rn == 0.0:
              # discrete spectrum
                print("%6d%6d%6d%6d%12.5E%12.2f%12.2f" % \
                      (rn,ner[n],0,0,(erav[n]/1.0e+06),-1.0,2.0))
                break
            n += 1

  # Sixth record (Discrete spectrum)
        import sys
        for m in range(len(er)):
            if  m%3 == 2 or m == len(er)-1:
                print("%12.5E%12.5E" % (er[m]/1.0e+06,ri[m]*fd[n]))
            else:
              # print "%12.5E%12.5E" % (er[m]/1.0e+06,ri[m]*fd[n]),
                sys.stdout.write("%12.5E%12.5E" % (er[m]/1.0e+06,ri[m]*fd[n]))


def write_file_8_stabl(za, awr, nlib, nmod, elis, sta, zzz, ccc, aaa, mmm, \
                       edate, auth):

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

  # First record (basic data)
    ccc = elms[int(zzz)]
    if mmm == "M" or mmm == "m":
         mmm = "m"
    elif mmm == "N" or mmm == "n":
        mmm = "n"

    sumq = 0.0; thalf = 0.0
    thf = "stable"

    print("%% %2s%3d%1s%12.5E%12.5E%14.7E%12.5E%12s" % \
          (ccc,aaa,mmm,za,awr,thalf,sumq,thf))

  # Second record (reference)
    print(reference+"    %-54s15/11/02" % (edate+" "+auth))

  # Third record (Decay mode ...)
    eaa = 0.0
    ebb = 0.0
    egg = 0.0
    ndk = 0
    nsp_now = 0
    spi = 0.0

    print("%6d%6d%6d%12.5E%12.5E%12.5E%12.5E" % \
          (ndk,nsp_now,0,ebb,egg,eaa,spi))
    #                 ^^^ <- lgam
                           # LGAM: Flag for fission yield (usually 0.)


# Main


files = os.listdir(pathA)
files.sort()

for file0 in files:
    #print(file0)
    #if file0 == 'dec-002_He_005.endf': sys.exit()
    file1 = os.path.join(pathA,file0)
    file2 = os.path.basename(file1)
  # print file2
    file000 = open(file1)

#   print "Data read echo ..."
  # File 1 (MF=1): General information
    za, awr, nlib, nmod, elis, sta, zzz, ccc, aaa, mmm, edate, auth = \
    file_1_read(file000)

  # File 8: Radioactive decay and fission product yield data
    nn = 0
    nprint = 0
    while nn < 10000: 
        nn += 1
        data = text_read(file000)
    # MF =   8 (Radioactive decay and fission product yield data) @ data[0][1],
    # MT = 457 (Radioactive decay data) @ data[0][2]
    #   print "MF = %3d, MT = %3d" % (data[0][1], data[0][2])
        if int(data[0][0]) == -1: 
          # print "  ... TEND"
          # print "  File 8 was not found."
            break
        elif data[0][1] == 8 and data[0][2] == 457:
          # HEAD ( dline=1 = data[0][3] ):
#           za = float(float_conv(data[1][0*11:(0+1)*11])) 
#           awr = float(float_conv(data[1][1*11:(1+1)*11]))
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
                data = list_read(file000)
                thalf = float(data[1])
                dthlf = float(data[2])
                nc = int(data[5])
                for m in range(nc):
                  if m%2 == 0:
                      deng.append(float(data[6+m+1]))
                  else:
                      ddeng.append(float(data[6+m+1]))

              # Spin, parity, and ... (mode of decay, Q-value, fraction)
                data = list_read(file000)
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
                    rtyp.append(float(data[(m+1)*6+1]))
                    rfs.append(float(data[(m+1)*6+2]))
                    q.append(float(data[(m+1)*6+3]))
                    dq.append(float(data[(m+1)*6+4]))
                    br.append(float(data[(m+1)*6+5]))
                    dbr.append(float(data[(m+1)*6+6]))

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
                    data = list_read(file000)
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

                  # LCON /= 1 (discrete spectrum)
                    if lcon_now != 1:
                    
                        for m in range(ner_now):
                            data = list_read(file000)
                          # for gamma-rays
                            if styp_now == 0.0:
                                er.append(float(data[1]))
                                der.append(float(data[2]))
                              # nt.append(int(data[5]))
                                nt_now = int(data[5])

                                rrtyp.append(float(data[6+1]))
                                ttyp.append(float(data[6+2]))
                                ri.append(float(data[6+3]))
                                dri.append(float(data[6+4]))
                              # ris.append(float(data[6+5]))
                              # dris.append(float(data[6+6]))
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
                        data = tab1_read(file000)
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
                                print("  Continuous spectrum: %s" % file2)
                                eint.append(int(data[6+1+m]))

                        for m in range(np_now*2):
                            if rrtyp_now == 0.0:
                                rp.append(float(data[6+nr_now+1+m]))

                      # LCOV = 1 (covariance data)
                      # if lcov_now != 0 and lcon_now != 0:
                        if lcov_now != 0:
                            data = list_read(file000)
                            if rrtyp_now == 0.0:
                                print("  Covariance data: %s" % file2)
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
                data = list_read(file000)
              # Spin, parity, and ... (mode of decay, Q-value, fraction)
                data = list_read(file000)
                spi = float(data[1])
                par = float(data[2])
                break 

          # file 8 ... read end.
            nprint = 1
            break

        else:
#           print "  ELSE"
            pass

    file000.close()

  # Output (spd-dcylib in DCHAIN)

    if nprint == 1:
        write_file_8(za, awr, nlib, nmod, elis, sta, zzz, ccc, aaa, mmm, \
                     edate, auth, rtyp, q, br, thalf, styp, erav, nsp, ndk, \
                     spi, rfs, ner, er, ri, fd, deng)
    else:
        write_file_8_stabl(za, awr, nlib, nmod, elis, sta, zzz, ccc, aaa, mmm, \
                           edate, auth)
      # print "File 8 was not found.: %2s-%3d%1s" % (ccc,aaa,mmm)
      # pass


