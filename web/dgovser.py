import sys
import os
import re
import numpy as np

#import importlib
#import utils  # your module
#importlib.reload(utils)

from utils import *
from series import *


### Input
Nmax=20
accode=sys.argv[1]
vars=read_vars(accode)
        

try:
#if True:
    ### Preps
    Target = re.sub(' ','',vars['organism'].upper())
    Targetori = re.sub('U', 'T',Target)
    ts=[int(vars['ts1']),int(vars['ts2'])]
    L=int(vars['pl'])
    T=float(vars['T'])
    
    Nprobes=ts[1]-ts[0]-L+2
    bad_alignments=[]
    domain_coverage={}
    fold_status={}
    if Nprobes>Nmax:
        message=f'ERROR: The entry triggers the evaluation of {Nprobes} probes, but the maximum number allowed is {Nmax}.'
    else:
        #dG1
        DG1,TS,Probe=dG1_series(vars,accode,Targetori,ts,L)
        
        #dG2
        DG2,TS,Probe=dG2_series(vars,accode,Targetori,ts,L)
        
        #dG3
        DG3,_,_=dG3_series(vars,accode,Targetori,ts,L,domain_coverage,fold_status)
        if fold_status.get('time_limit') and not DG3:
            message=time_limit_error()
        else:
            if len(vars['targetmolecule'])==3:
                parse_dnd(accode,bad_alignments,'target')

            # The time limit stopped dG3 part-way: keep only the probes whose dG3 was calculated.
            if fold_status.get('time_limit'):
                DG1,DG2,TS,Probe=DG1[:len(DG3)],DG2[:len(DG3)],TS[:len(DG3)],Probe[:len(DG3)]

            #dGov
            DGov=[]
            for i in range(len(DG1)):
                DGov.append(deltaGov(T, DG1[i], DG2[i], DG3[i]))

            # Write and Plot
            writeAndPlot(DGov,TS,Probe,accode,'ov')


            # Output
            message=f'A total of {len(Probe)} probes were evaluated, and their corresponding ΔG°overall values are plotted below as a function of the 5′ end position in the target sequence.'
            if fold_status.get('time_limit'):
                message+=time_limit_warning(vars,Targetori,ts,L,len(DG3))

    alignment_warning=get_alignment_warning(bad_alignments,vars['targetmolecule'],vars['domain'],'deltaGoverall%20series',domain_coverage=domain_coverage)              
    write_vars([message,alignment_warning],accode,dlm1=';') 
except:
#if False:
    import traceback

    input_file = f'userFiles/inputVars_{accode}.txt'
    log_file = f'log/dgov_inputVars_{accode}.txt'
    no_file_marker = f'log/no_file_found_{accode}'
    error_log = f'log/error_{accode}'

    if os.path.exists(input_file):
        os.system(f'cp "{input_file}" "{log_file}"')
    else:
        with open(no_file_marker, 'w') as f:
            f.write('')

    with open(error_log, 'w') as f:
        f.write(traceback.format_exc())

    os.system('python3 cleanup_log.py')
    
### Clean up intermediate files (preserve outputVars, heplot, faplot, facurve)
os.system('rm -f userFiles/inputVars_'+accode+'.* userFiles/probe_'+accode+'.* userFiles/probe_'+accode+'-*_'+accode+'.* userFiles/target_'+accode+'.* userFiles/combined*_'+accode+'.* userFiles/targetsite_'+accode+'.* userFiles/antisense_'+accode+'.*')



