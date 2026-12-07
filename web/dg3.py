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
    
    Nprobes=ts[1]-ts[0]-L+2
    bad_alignments=[]
    domain_coverage={}
    fold_status={}
    DG3=[]
    if Nprobes>Nmax:
        message=f'ERROR: The entry triggers the evaluation of {Nprobes} probes, but the maximum number allowed is {Nmax}.'
    else:
        DG3,TS,Probe=dG3_series(vars,accode,Targetori,ts,L,domain_coverage,fold_status)
        if fold_status.get('time_limit') and not DG3:
            message=time_limit_error()
        else:
            writeAndPlot(DG3,TS,Probe,accode,3)
            if len(vars['targetmolecule'])==3:
                parse_dnd(accode,bad_alignments,'target')

            # Output
            message=f'A total of {len(Probe)} probes were evaluated, and their corresponding ΔG°3 values are plotted below as a function of the 5′ end position in the target sequence.'
            if fold_status.get('time_limit'):
                message+=time_limit_warning(vars,Targetori,ts,L,len(DG3))

    # DG3 is empty when no probe was evaluated (too many probes asked for, or the time limit): max() of it
    # raised NameError and hid the "maximum number allowed" message until 2026-12-06.
    alignment_warning=get_alignment_warning(bad_alignments,vars['targetmolecule'],vars['domain'],'deltaG3%20series',max(DG3) if DG3 else -9999,domain_coverage=domain_coverage)              
    write_vars([message,alignment_warning],accode,dlm1=';') 
except:
#if False:
    import traceback

    input_file = f'userFiles/inputVars_{accode}.txt'
    log_file = f'log/dg3_inputVars_{accode}.txt'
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



