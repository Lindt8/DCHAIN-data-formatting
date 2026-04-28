'''
Created on May 24, 2019

@author: Hunter
'''
from dask.dataframe.io.tests.test_json import df
'''
This code simply seeks to study the relationship between A, Q, and 
the probability a B+/EC decay results in positron emission.
'''

import numpy as np
import os
import sys
import matplotlib.pyplot as plt
import time
import re
from mpl_toolkits.mplot3d import Axes3D  # noqa: F401 unused import
import matplotlib.cm as cm


from Hunters_tools import *   # see: https://github.com/Lindt8/Hunters-tools


import seaborn as sns
import pandas as pd
from pandas.plotting import scatter_matrix
## for machine learning
from sklearn import model_selection, preprocessing, feature_selection, ensemble, linear_model, metrics, decomposition
from sklearn.model_selection import train_test_split
from sklearn.model_selection import cross_val_score
from sklearn.model_selection import StratifiedKFold
from sklearn.metrics import classification_report
from sklearn.metrics import confusion_matrix
from sklearn.metrics import accuracy_score
from sklearn.metrics import r2_score
from sklearn.linear_model import LogisticRegression
from sklearn.tree import DecisionTreeClassifier
from sklearn.neighbors import KNeighborsClassifier
from sklearn.discriminant_analysis import LinearDiscriminantAnalysis
from sklearn.naive_bayes import GaussianNB
from sklearn.svm import SVC
from sklearn.datasets import make_regression
from sklearn.linear_model import LinearRegression
from sklearn.model_selection import RepeatedKFold
from sklearn.linear_model import HuberRegressor
from sklearn.linear_model import RANSACRegressor
from sklearn.linear_model import TheilSenRegressor

from sklearn import model_selection
from sklearn.linear_model import LinearRegression
from sklearn.linear_model import Ridge
from sklearn.linear_model import Lasso
from sklearn.linear_model import ElasticNet
from sklearn.neighbors import KNeighborsRegressor
from sklearn.tree import DecisionTreeRegressor
from sklearn.svm import SVR
from sklearn.ensemble import RandomForestRegressor
from sklearn.metrics import r2_score
from sklearn.model_selection import train_test_split
from sklearn.metrics import mean_squared_error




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
    
    # Try logistic function
    I = 1.0 # max value
    x = Q
    
    #x1 = 6
    #k = 0.7
    
    # constants for function parameters
    # Optimized with Excel GRG Nonlinear solver
    ck1 = 168.18
    ck2 = 1.146
    cx1 = 1e-4
    cx2 = 0.000214
    cx3 = 2.2216
    cm1 = 0.00294
    cm2 = 2.818
    
    # Original values
    # ck1 = 169.68
    # ck2 = 1.118
    # cx1 = 1e-4
    # cx2 = 0.0039
    # cx3 = 2.2187
    # cm1 = 0.0031
    # cm2 = 2.8169
    
    #k = 326.81 * A**(-1.282)
    #k = (-1e-6)*A**3 + (7e-4)*A**2 -0.1149*A + 6.8579 # steepness ACTUAL FIT PARAMETERS
    #k = 169.68*A**(-1.118) # steepness ACTUAL FIT PARAMETERS
    #x1 = (1e-4)*A**2 - 0.0039*A + 2.2187 # center of S ACTUAL FIT PARAMETERS
    k = ck1*A**(-1*ck2) # steepness ACTUAL FIT PARAMETERS
    x1 = (cx1)*A**2 - cx2*A + cx3 # center of S ACTUAL FIT PARAMETERS
    
    #k = (-1e-6)*A**3 + (7e-4)*A**2 -0.1133*A + 6.8313 # steepness TESTING FIT PARAMETERS
    #k = 169.68*A**(-1.118) # steepness TESTING FIT PARAMETERS
    #x1 = (9e-5)*A**2 - 0.0035*A + 1.6764 # center of S TESTING FIT PARAMETERS
    
    if x < x1: # make left side of curve steeper
        #m = (0.0031*A + 2.8169)
        #m = 1.5
        #m = ((4e-7)*A**3 + 0.0002*A**2 - 0.0149*A + 3.3254) # steepness multiplier for low Q ACTUAL FIT PARAMETERS
        #m = abs((-2e-6)*A**3 + 0.0005*A**2 - 0.0413*A + 3.8368) # steepness multiplier for low Q TESTING FIT PARAMETERS
        m = cm1*A + cm2 # steepness multiplier for low Q ACTUAL FIT PARAMETERS (if using linear fit)
        
        k = m*k
        
    if k>5: k = 5
    
    if Q < Q1:
        Ibp = 0.0
    else:
        Ibp = I/(1+np.exp(-1*k*(x-x1))) 
    
    return Ibp



# Timer start
start = time.time()

# Folder containing all other relevant paths to this script
base_local_path = r"C:\work\\"
base_projectdir_path = base_local_path + r"JAEA_postdoc\Induced_Activity_Project\DCHAIN_data_formatting\DCHAIN_data_files\\"


#old_ec_lib_fname = 'ORIGINAL_lib_ec'
ec_lib_fnames = ['ENSDF_ec_lib','JENDL_ec_lib-from_annihilation_gammas','JENDL_ec_lib-from_positron_events','HYBRID_ec_lib']
ec_lib_fname = ec_lib_fnames[3] # ['ENSDF_ec_lib','JENDL_ec_lib-from_annihilation_gammas','JENDL_ec_lib-from_positron_events']


f = open(base_projectdir_path+ec_lib_fname)
ec_lib_txt = f.readlines()
f.close()

Dname, I_Bp, I_EC, Dnote, Q = parse_EC_lib_file(ec_lib_txt)
np.save(base_projectdir_path+'EC_Dname_list.npy',Dname)

# remove calculated intensity values, gather A values, remove isomeric states
I_list = [] # isotope names
A_list = [] # A values
Q_list = [] # Q values (MeV)
IBp_list=[] # Fraction of B+/EC decays resulting in positron emission

Z_list = [] 
N_list = []

for i in range(len(Dname)):
    
    # skip isomers
    if Dname[i][-1] != ' ': continue
    
    # skip all entries that weren't directly taken from file (i.e. calculated values)
    if Dnote[i] != '  ': continue
    
    A = int(Dname[i][2:5])
    
    Z = Element_Sym_to_Z(Dname[i][:2])
    N = A - Z
    
    I_list.append(Dname[i])
    A_list.append(A)
    Q_list.append(float(Q[i]))
    IBp_list.append(float(I_Bp[i]))
    
    Z_list.append(Z)
    N_list.append(N)

A = np.array(A_list)
Q = np.array(Q_list)
IBp = np.array(IBp_list)

Z = np.array(Z_list)
N = np.array(N_list)





generate_colored_IQA_scatter_plot = True 
overlay_IBp_of_QA_function = True

make_3d_scatter_plot = False #True

make_paper_size_plots = True # False makes old plots in notes, True makes more condensed versions for paper

calculate_variance_from_known_data = False
bin_masses_together = True
mass_bin_size = 3
binning_function = ['median','average'] # 'median' or 'average'

save_figures = False



play_with_machine_learning = False 



fi_IBp = 1
IBp_function_names = ['original','new_v1']
IBp_functions = ['original','new']
IBp_function_to_use = IBp_functions[fi_IBp]


if make_paper_size_plots:
    qmax = 19
else:
    qmax = 18



# if desired, restrict dataset
restrict_dataset = False
if restrict_dataset:
    #condition=  ((IBp<=0.02) & (IBp>=0.01))
    A_min = 170
    A_max = 210
    condition=  ((A>=A_min) & (A<=A_max))
    A = A[condition]
    Q = Q[condition]
    IBp = IBp[condition]
    Z = Z[condition]
    Z = N[condition]
    
    print(A[0],A[-1])




Aall = np.arange(1,261)
Zero_percent_line = ((1.22-1.022)/250)*Aall + 1.022
#NinetyNine_percent_line = ((11.2)/82.2)*Aall + 0.022
#NinetyNine_percent_line = ((10.1)/82)*Aall + 0.522
NinetyNine_percent_line = 6.9*np.log(0.05*(Aall+15.5)) - 1.0


# make surface/array representing the IBp(Q,A) function
# Coarse
#Q_range = np.arange(0.5,18.5,0.5)
#A_range = np.arange(1,261,5)
# Fine
Q_range = np.arange(0.1,qmax+0.1,0.1)
A_range = np.arange(1,261,1)
xx, yy = np.meshgrid(Q_range, A_range)
IBp_map = np.zeros((len(Q_range),len(A_range)))

for qi in range(len(Q_range)):
    for ai in range(len(A_range)):
        if IBp_function_to_use == 'original':
            IBp_map[qi,ai] = calculate_Ibp_from_Q_and_A_original(Q_range[qi], A_range[ai])
        elif IBp_function_to_use == 'new':
            IBp_map[qi,ai] = calculate_Ibp_from_Q_and_A_new(Q_range[qi], A_range[ai])


'''
sample_I = []
sample_A = 0.5*(A_min + A_max)
for Qi in Q_range:
    sample_I.append(calculate_Ibp_from_Q_and_A_new(Qi, sample_A))


plt.plot(Q,IBp,'o',markersize=2)
plt.plot(Q_range,sample_I)
plt.xlabel('Q')
plt.ylabel(r'I$_{\beta+}$')
plt.show()
'''

figi = 0





if play_with_machine_learning:
    dataset = pd.DataFrame(list(zip(A,Q,IBp)),columns =['A', 'Q', 'IBp'])
    df = dataset
    # Split-out validation dataset
    #array = dataset.values
    #X = array[:,0:-1]
    #y = array[:,-1]
    #y = dataset['IBp']
    #X = dataset.drop('IBp',axis=1)
    #x_train, x_test, y_train, y_test = train_test_split(X, y, test_size=0.20, random_state=1)
    
    normalize_predictors = False
    
    target_column = ['IBp'] 
    predictors = list(set(list(df.columns))-set(target_column))
    if normalize_predictors: df[predictors] = df[predictors]/df[predictors].max()  # normalize predictor columns to unity
    #print(df.describe())
    
    X = df[predictors].values
    y = df[target_column].values
    
    X_train, X_test, y_train, y_test = train_test_split(X, y, test_size=0.20, random_state=40)
    #print(X_train.shape); print(X_test.shape)
    
    '''
    dtree = DecisionTreeRegressor(max_depth=6, min_samples_leaf=0.13, random_state=3)
    dtree.fit(X_train, y_train)
    pred_train_tree= dtree.predict(X_train)
    print(np.sqrt(mean_squared_error(y_train,pred_train_tree)))
    print(r2_score(y_train, pred_train_tree))
    pred_test_tree= dtree.predict(X_test)
    print(np.sqrt(mean_squared_error(y_test,pred_test_tree))) 
    print(r2_score(y_test, pred_test_tree))
    predictions = dtree.predict(X_test)
    
    model = dtree
    '''
    
    
    #RF model
    # this one is somewhat promising or at least has potential
    model_rf = RandomForestRegressor(n_estimators=700, oob_score=True, random_state=100)
    model_rf.fit(X_train, y_train) 
    pred_train_rf= model_rf.predict(X_train)
    print(np.sqrt(mean_squared_error(y_train,pred_train_rf)))
    print(r2_score(y_train, pred_train_rf))
    
    pred_test_rf = model_rf.predict(X_test)
    print(np.sqrt(mean_squared_error(y_test,pred_test_rf)))
    print(r2_score(y_test, pred_test_rf))
    
    predictions = model_rf.predict(X_test)
    model = model_rf
    
    
    #sys.exit()
    
    '''
    model = linear_model.LinearRegression()
    #model = TheilSenRegressor() # RANSACRegressor() # HuberRegressor()
    model.fit(X_train, y_train)
    #print(model.coef_)
    predictions = model.predict(X_test)
    #plt.hist(y_test - predictions)
    '''
    
    
    
    #print(np.sqrt(metrics.mean_squared_error(y_test, predictions)))
    
    Q2 = []
    A2 = [] 
    for qi in Q_range:
        for ai in A_range:
            if normalize_predictors:
                Q2.append(qi/max(Q_range))
                A2.append(ai/max(A_range))
            else:
                Q2.append(qi)
                A2.append(ai)
            
    xdataset2 = pd.DataFrame(list(zip(A2,Q2)),columns =['A', 'Q'])
    preds2 = model.predict(xdataset2)
    IBp_map = np.zeros((len(Q_range),len(A_range)))
    for qi in range(len(Q_range)):
        for ai in range(len(A_range)):
            IBp_map[qi,ai] = preds2[ai+qi*len(A_range)]
    
    
    
    # figure
    fig = plt.figure(1)
    ax  = plt.subplot(111)
    make_paper_size_plots = False 
    if make_paper_size_plots:
        #fig.set_size_inches(5,3.5)
        fig.set_size_inches(4.5,3.0)
        fs = 14 
        fst = 14
        if not overlay_IBp_of_QA_function:
            title_str = ''# r'I$_{\beta^+}$'+' '+r'per EC/$\beta^+$ decay'
            bar_label = r'I$_{\beta^+}$'+' '+r'per $\beta^{+}/$EC decay'
        elif fi_IBp==0: # old original function
            title_str = r'Original model' # + r' I$_{\beta^+}$' + ' per decay'
            bar_label = r'I$_{\beta^+}$'+' '+r'per $\beta^{+}/$EC decay'
        else: 
            title_str = r'New model' # + r' I$_{\beta^+}$' + ' per decay'
            bar_label = r'I$_{\beta^+}$'+' '+r'per $\beta^{+}/$EC decay'
        leg_alpha = 0.75
        leg_size = 10.5 # 12
    else:
        fig.set_size_inches(8.5,4.75)
        fs = 14 
        fst = 16
        title_str = r'Probability of positron emission I$_{\beta^+}$'+' '+r'per $\beta^{+}/$EC decay'
        bar_label = ''
        leg_alpha = 0.95
        leg_size = 12
    
    
    
    # data
    if overlay_IBp_of_QA_function:
        ext = [0, 260, 0, qmax]
        im = ax.imshow(IBp_map,  interpolation='bilinear', cmap=cm.jet, origin='lower', extent=ext, alpha=0.5, aspect='auto') #@UndefinedVariable
    #sc = plt.scatter(A, Q, c=IBp, s=500, alpha=0.2, cmap='jet')
    sc = plt.scatter(A, Q, c=IBp, s=10, cmap='jet',edgecolor='k',linewidth=0.1)
    plt.plot(Aall,Zero_percent_line,'b',linewidth=1,label=r'I$_{\beta^+}=0\%$')
    plt.plot(Aall,NinetyNine_percent_line,'r',linewidth=1,label=r'I$_{\beta^+}=99\%$')
    
    # plot labeling
    plt.xlabel(r'A $_{(nucleon\, \#)}$',size=fs)
    plt.ylabel('Q-value [MeV]',size=fs)
    
    plt.title(title_str,size=fst)
    
    # plot settings
    #plt.xscale('log')
    #plt.yscale('log')
    minor_x_ticks = np.arange(0, 270, 10)
    ax.set_xticks(minor_x_ticks, minor=True)
    minor_y_ticks = np.arange(0, qmax+1, 1)
    ax.set_yticks(minor_y_ticks, minor=True)
    plt.grid(b=True, which='major', linestyle='-', alpha=0.25)
    plt.grid(b=True, which='minor', linestyle='-', alpha=0.10)
    #plt.xticks(projectile_As,projectile_As_str)
    plt.xlim([0,260])
    plt.ylim([0,qmax])
    if make_paper_size_plots:
        plt.legend(loc='upper center', prop={'size': leg_size},framealpha=leg_alpha,ncol=2)
    else:
        plt.legend(loc='upper right', prop={'size': leg_size},framealpha=leg_alpha)
    cbar = plt.colorbar(sc)
    cbar.set_label(bar_label,size=fs)
    #cbar.set_clim(0.0, 1.0)
    fig.tight_layout()
    
    if overlay_IBp_of_QA_function:
        add_to_title = '_with_'+IBp_function_names[fi_IBp]+'_function_overlaid'
    else:
        add_to_title = ''
    if make_paper_size_plots:
        add_to_title += '_papersize'
    window_title = 'machine_learning_' + "IBp_vs_Q_vs_A_colorplot" + add_to_title
    fig.canvas.set_window_title(window_title)
    plot_save_path = r'C:\JAEA_work_environment\JAEA postdoc\Induced_Activity_Project\Notes_documentation\images\\' + window_title + '.pdf'
    if save_figures: fig.savefig(plot_save_path, facecolor=(0,0,0,0))
    
    plt.show()
    #plt.close(fig)
    
    
    
    
    
    
    
    
    
    
    
    
    
    
    
    
    
    plt.show()
    sys.exit()




if calculate_variance_from_known_data:
    list_known_minus_calc = [[],[]]
    list_abs_diff = [[],[]]
    
    print_known_data_for_Excel = False 
    if print_known_data_for_Excel:
        pstr = ''
        for i in range(len(A)):
            pstr += '{}\t{}\t{}\n'.format(str(Q[i]),str(A[i]),str(IBp[i]))
        print(pstr)
    
    
    for j in range(len(IBp_functions)):
        IBp_function_to_use = IBp_functions[j]
        
        calc_IBp_list = []
        for i in range(len(A)):
            if IBp_function_to_use == 'original':
                I_calc = calculate_Ibp_from_Q_and_A_original(Q[i], A[i])
            elif IBp_function_to_use == 'new':
                I_calc = calculate_Ibp_from_Q_and_A_new(Q[i], A[i])
            calc_IBp_list.append(I_calc)
            
        
        
        for i in range(len(A)):
            diff_I = IBp[i] - calc_IBp_list[i]
            list_known_minus_calc[j].append(diff_I)
            list_abs_diff[j].append(abs(diff_I))
            
           
        mean_diff = np.average(list_known_minus_calc[j])
        mean_abs_diff = np.average(list_abs_diff[j])
        median_diff = np.median(list_known_minus_calc[j])
        median_abs_diff = np.median(list_abs_diff[j])
        
        # https://en.wikipedia.org/wiki/Coefficient_of_determination
        mean_known_IBp = np.mean(IBp)
        ss_tot = 0
        ss_reg = 0 
        ss_res = 0
        for i in range(len(A)):
            ss_tot += (IBp[i] - mean_known_IBp)**2
            ss_reg += (calc_IBp_list[i] - mean_known_IBp)**2
            ss_res += (IBp[i] - calc_IBp_list[i])**2
        r_squared = 1 - (ss_res/ss_tot)
        
        pstr =  'Deviation between known and calculated data for the {} function:\n'.format(IBp_function_to_use)
        pstr += '        Known-Calc  |Known-Calc|\n'
        pstr += ' Mean   {:.5f}%    {:.5f}%\n'.format(100*mean_diff,100*mean_abs_diff)
        pstr += ' Median {:.5f}%    {:.5f}%\n'.format(100*median_diff,100*median_abs_diff)
        pstr += ' R^2    {:.5f} \n'.format(r_squared)
        print(pstr)
        
    
    c_old = (1,0,0,0.35)
    c_new = (0,0,1,0.35)
    
    fs=13
    fsl=11
    ms = 3
    
    figi += 1
    fig1a = plt.figure(figi)
    ax  = plt.subplot(111)
    fig1a.set_size_inches(4,3)
    plt.plot(A,list_known_minus_calc[0],'o',markersize=ms,c=c_old,label='original')
    plt.plot(A,list_known_minus_calc[1],'o',markersize=ms,c=c_new,label='new')
    plt.legend(loc='best',fontsize=fsl)
    plt.xlabel('A',fontsize=fs)
    plt.ylabel(r'Known - Calculated $I_{\beta+}$',fontsize=fs)
    #plt.title()
    plt.grid(b=True, which='major', linestyle='-', alpha=0.25)
    plt.grid(b=True, which='minor', linestyle='-', alpha=0.10)
    plt.ylim([-1,1])
    fig1a.tight_layout()
    window_title = "IBp_new_vs_old_differences_for_known_vals" 
    fig1a.canvas.set_window_title(window_title)
    plot_save_path = r'C:\JAEA_work_environment\JAEA postdoc\Induced_Activity_Project\Notes_documentation\images\\' + window_title + '.pdf'
    if save_figures: fig1a.savefig(plot_save_path, facecolor=(0,0,0,0))
    
    figi += 1
    fig1b = plt.figure(figi)
    ax  = plt.subplot(111)
    fig1b.set_size_inches(4,3)
    plt.plot(A,list_abs_diff[0],'o',markersize=ms,c=c_old,label='original')
    plt.plot(A,list_abs_diff[1],'o',markersize=ms,c=c_new,label='new')
    plt.legend(loc='best',fontsize=fsl)
    plt.xlabel('A',fontsize=fs)
    plt.ylabel(r'|Known - Calculated| $I_{\beta+}$',fontsize=fs)
    #plt.title()
    plt.grid(b=True, which='major', linestyle='-', alpha=0.25)
    plt.grid(b=True, which='minor', linestyle='-', alpha=0.10)
    plt.ylim([0,1])
    fig1b.tight_layout()
    window_title = "IBp_new_vs_old_abs_differences_for_known_vals" 
    fig1b.canvas.set_window_title(window_title)
    plot_save_path = r'C:\JAEA_work_environment\JAEA postdoc\Induced_Activity_Project\Notes_documentation\images\\' + window_title + '.pdf'
    if save_figures: fig1b.savefig(plot_save_path, facecolor=(0,0,0,0))
    
    if bin_masses_together:
        A_all = range(0,max(A)+1+mass_bin_size,mass_bin_size)
        
        for bfi in range(len(binning_function)):
            bin_fcn = binning_function[bfi]
            
            binned_deviations = np.zeros((len(A_all),2,2)) # A, old/new, pure/abs
            
            for j in range(len(A_all)):
                if len(np.array(list_known_minus_calc[0])[A==A_all[j]])>0:
                    if bin_fcn=='median':
                        binned_deviations[j,0,0] = np.median(np.array(list_known_minus_calc[0])[(A>=A_all[j]) & (A<A_all[j+1])])
                        binned_deviations[j,1,0] = np.median(np.array(list_known_minus_calc[1])[(A>=A_all[j]) & (A<A_all[j+1])])
                        binned_deviations[j,0,1] = np.median(np.array(list_abs_diff[0])[(A>=A_all[j]) & (A<A_all[j+1])])
                        binned_deviations[j,1,1] = np.median(np.array(list_abs_diff[1])[(A>=A_all[j]) & (A<A_all[j+1])])
                    else:
                        binned_deviations[j,0,0] = np.average(np.array(list_known_minus_calc[0])[(A>=A_all[j]) & (A<A_all[j+1])])
                        binned_deviations[j,1,0] = np.average(np.array(list_known_minus_calc[1])[(A>=A_all[j]) & (A<A_all[j+1])])
                        binned_deviations[j,0,1] = np.average(np.array(list_abs_diff[0])[(A>=A_all[j]) & (A<A_all[j+1])])
                        binned_deviations[j,1,1] = np.average(np.array(list_abs_diff[1])[(A>=A_all[j]) & (A<A_all[j+1])])
                else:
                    binned_deviations[j,0,0] = None
                    binned_deviations[j,1,0] = None
                    binned_deviations[j,0,1] = None
                    binned_deviations[j,1,1] = None
                
            #list_known_minus_calc[0] = binned_deviations[:,0,0]
            #list_known_minus_calc[1] = binned_deviations[:,1,0]
            #list_abs_diff[0] = binned_deviations[:,0,1]
            #list_abs_diff[1] = binned_deviations[:,1,1]
                
            #A = A_all
            
            
            barw = 1.0*mass_bin_size
            
            figi += 1
            fig1c = plt.figure(figi)
            ax  = plt.subplot(111)
            fig1c.set_size_inches(4,3)
            plt.bar(A_all,binned_deviations[:,0,0],color=c_old,label='original',width=barw)
            plt.bar(A_all,binned_deviations[:,1,0],color=c_new,label='new',width=barw)
            plt.legend(loc='best',fontsize=fsl)
            plt.xlabel('A',fontsize=fs)
            ylab = bin_fcn[0].upper() + bin_fcn[1:] + '\n' + r'Known - Calculated $I_{\beta+}$'
            plt.ylabel(ylab,fontsize=fs)
            #plt.title()
            plt.grid(b=True, which='major', linestyle='-', alpha=0.25)
            plt.grid(b=True, which='minor', linestyle='-', alpha=0.10)
            #plt.ylim([-1,1])
            fig1c.tight_layout()
            window_title = "IBp_new_vs_old_differences_for_known_vals_binned_by_"+bin_fcn
            fig1c.canvas.set_window_title(window_title)
            plot_save_path = r'C:\JAEA_work_environment\JAEA postdoc\Induced_Activity_Project\Notes_documentation\images\\' + window_title + '.pdf'
            if save_figures: fig1c.savefig(plot_save_path, facecolor=(0,0,0,0))
            
            figi += 1
            fig1d = plt.figure(figi)
            ax  = plt.subplot(111)
            fig1d.set_size_inches(4,3)
            plt.bar(A_all,binned_deviations[:,0,1],color=c_old,label='original',width=barw)
            plt.bar(A_all,binned_deviations[:,1,1],color=c_new,label='new',width=barw)
            plt.legend(loc='best',fontsize=fsl)
            plt.xlabel('A',fontsize=fs)
            ylab = bin_fcn[0].upper() + bin_fcn[1:] + '\n' + r'|Known - Calculated| $I_{\beta+}$'
            plt.ylabel(ylab,fontsize=fs)
            #plt.title()
            plt.grid(b=True, which='major', linestyle='-', alpha=0.25)
            plt.grid(b=True, which='minor', linestyle='-', alpha=0.10)
            #plt.ylim([0,1])
            fig1d.tight_layout()
            window_title = "IBp_new_vs_old_abs_differences_for_known_vals_binned_by_"+bin_fcn 
            fig1d.canvas.set_window_title(window_title)
            plot_save_path = r'C:\JAEA_work_environment\JAEA postdoc\Induced_Activity_Project\Notes_documentation\images\\' + window_title + '.pdf'
            if save_figures: fig1d.savefig(plot_save_path, facecolor=(0,0,0,0))
    
    
    
    
    
    plt.show()


if generate_colored_IQA_scatter_plot:
    
    # figure
    fig = plt.figure(1)
    ax  = plt.subplot(111)
    if make_paper_size_plots:
        #fig.set_size_inches(5,3.5)
        fig.set_size_inches(4.5,3.0)
        fs = 14 
        fst = 14
        if not overlay_IBp_of_QA_function:
            title_str = ''# r'I$_{\beta^+}$'+' '+r'per EC/$\beta^+$ decay'
            bar_label = r'I$_{\beta^+}$'+' '+r'per $\beta^{+}/$EC decay'
        elif fi_IBp==0: # old original function
            title_str = r'Original model' # + r' I$_{\beta^+}$' + ' per decay'
            bar_label = r'I$_{\beta^+}$'+' '+r'per $\beta^{+}/$EC decay'
        else: 
            title_str = r'New model' # + r' I$_{\beta^+}$' + ' per decay'
            bar_label = r'I$_{\beta^+}$'+' '+r'per $\beta^{+}/$EC decay'
        leg_alpha = 0.75
        leg_size = 10.5 # 12
    else:
        fig.set_size_inches(8.5,4.75)
        fs = 14 
        fst = 16
        title_str = r'Probability of positron emission I$_{\beta^+}$'+' '+r'per $\beta^{+}/$EC decay'
        bar_label = ''
        leg_alpha = 0.95
        leg_size = 12
    
    # data
    if overlay_IBp_of_QA_function:
        ext = [0, 260, 0, qmax]
        im = ax.imshow(IBp_map,  interpolation='bilinear', cmap=cm.jet, origin='lower', extent=ext, alpha=0.5, aspect='auto') #@UndefinedVariable
    #sc = plt.scatter(A, Q, c=IBp, s=500, alpha=0.2, cmap='jet')
    sc = plt.scatter(A, Q, c=IBp, s=10, cmap='jet',edgecolor='k',linewidth=0.1)
    plt.plot(Aall,Zero_percent_line,'b',linewidth=1,label=r'I$_{\beta^+}=0\%$')
    plt.plot(Aall,NinetyNine_percent_line,'r',linewidth=1,label=r'I$_{\beta^+}=99\%$')
    
    # plot labeling
    plt.xlabel(r'A $_{(nucleon\, \#)}$',size=fs)
    plt.ylabel('Q-value [MeV]',size=fs)
    
    plt.title(title_str,size=fst)
    
    # plot settings
    #plt.xscale('log')
    #plt.yscale('log')
    minor_x_ticks = np.arange(0, 270, 10)
    ax.set_xticks(minor_x_ticks, minor=True)
    minor_y_ticks = np.arange(0, qmax+1, 1)
    ax.set_yticks(minor_y_ticks, minor=True)
    plt.grid(b=True, which='major', linestyle='-', alpha=0.25)
    plt.grid(b=True, which='minor', linestyle='-', alpha=0.10)
    #plt.xticks(projectile_As,projectile_As_str)
    plt.xlim([0,260])
    plt.ylim([0,qmax])
    if make_paper_size_plots:
        plt.legend(loc='upper center', prop={'size': leg_size},framealpha=leg_alpha,ncol=2)
    else:
        plt.legend(loc='upper right', prop={'size': leg_size},framealpha=leg_alpha)
    cbar = plt.colorbar(sc)
    cbar.set_label(bar_label,size=fs)
    #cbar.set_clim(0.0, 1.0)
    fig.tight_layout()
    
    if overlay_IBp_of_QA_function:
        add_to_title = '_with_'+IBp_function_names[fi_IBp]+'_function_overlaid'
    else:
        add_to_title = ''
    if make_paper_size_plots:
        add_to_title += '_papersize'
    window_title = "IBp_vs_Q_vs_A_colorplot" + add_to_title
    fig.canvas.set_window_title(window_title)
    plot_save_path = r'C:\JAEA_work_environment\JAEA postdoc\Induced_Activity_Project\Notes_documentation\images\\' + window_title + '.pdf'
    if save_figures: fig.savefig(plot_save_path, facecolor=(0,0,0,0))
    
    plt.show()
    #plt.close(fig)


if make_3d_scatter_plot:
    
    # plot the surface    
    plt3d = plt.figure().gca(projection='3d')
    plt3d.plot_surface(xx, yy, IBp_map.T, color='r', alpha=0.2)
    
    # Ensure that the next plot doesn't overwrite the first plot
    ax = plt.gca()     
    
    #fig = plt.figure(2)
    #ax = fig.add_subplot(111, projection='3d')
    
    xs = Q
    ys = A
    zs = IBp
    ax.scatter(xs, ys, zs,'b', marker='o')
    
    ax.set_xlabel('Q (MeV)')
    ax.set_ylabel('A')
    ax.set_zlabel(r'I$_{\beta+}$')
    
    plt.show()
    
    


print("\nDone.   ({:0.2f} seconds elapsed)".format(time.time()-start)) 