from utils import *

def dG1_series(vars,accode,Targetori,ts,L):
    ## Thermo
    T=float(vars['T'])
    NA=float(vars['NA'])
    stack, deltaH, deltaS = read_stacking_file('inputFiles/stacking.txt')    
    
    ## dG1
    DG1,Probe,TS=[],[],[]
    ts1=ts[0]
    ts2=ts1+L-1
    while ts2<=ts[1]:
        probe=fprobeseq(Targetori,ts1,ts2);
        Probe.append(probe)
        TS.append((ts1,ts2))
        DG1.append(fnearestneighbor(probe,stack,deltaH,deltaS,T,NA))
        ts1=ts1+1
        ts2=ts1+L-1


    return DG1, TS, Probe
    
def dG2_series(vars,accode,Targetori,ts,L):
    ## Thermo
    T=float(vars['T'])
    NA=float(vars['NA'])

    ## dG2
    DG2,Probe,TS=[],[],[]
    ts1=ts[0]
    ts2=ts1+L-1
    while ts2<=ts[1]:
        probe=fprobeseq(Targetori,ts1,ts2);
        Probe.append(probe)
        TS.append((ts1,ts2))
        DG2.append(deltaG2(probe, T, NA, accode))
        ts1=ts1+1
        ts2=ts1+L-1
    
    return DG2, TS, Probe
    
def dG3_series(vars,accode,Targetori,ts,L,domain_coverage=None,fold_status=None):
    ## Thermo
    T=float(vars['T'])
    NA=float(vars['NA'])
    targetmolecule=vars['targetmolecule']
    domain=vars['domain']

    # WHAT: the unconstrained fold of each folded sequence, calculated once and shared by every probe on it.
    # WHY: it is the same for every probe on the same sequence (the whole submitted sequence for "Other",
    # one reference domain for LSU/SSU). Folding it again for each probe made a 20-probe series on a
    # 2,590-nt sequence 40 folds of about 10 s each, far past the load balancer's limit, and the user got
    # "504 Gateway Time-out" (Dan Noguera, 2026-12-06). It is now 21 folds.
    DG3f_by_sequence={}
    def series_dG3(fiveprime,threeprime):
        with open('userFiles/target_'+accode+'.seq', 'r') as file:
            sequence=file.read()
        if sequence not in DG3f_by_sequence:
            DG3f_by_sequence[sequence]=deltaG3_unconstrained(T, NA, accode)
        DG3_this,_=deltaG3(fiveprime, threeprime, T, NA, accode, DG3f=DG3f_by_sequence[sequence]);
        return DG3_this

    # A series that runs out of time (FoldTimeLimit) returns the probes it finished and sets
    # fold_status['time_limit']. The caller owns fold_status, so the return values do not change.
    DG3,Probe,TS=[],[],[]
    try:
        #dG3
        ts1=ts[0]
        ts2=ts1+L-1
        if len(targetmolecule)==3:
            fiveprime,threeprime=newaligner(Targetori, ts1, ts2, targetmolecule, domain, accode,domain_coverage=domain_coverage);
        else:
            with open('userFiles/target_'+accode+'.seq', 'w') as file:
                file.write('>target\n')
                file.write(f'{Targetori}\n')
            fiveprime,threeprime=(ts1,ts2)
        #print(targetsite,fiveprime,threeprime)
        DG3.append(series_dG3(fiveprime,threeprime))
        Probe.append(fprobeseq(Targetori,ts1,ts2))
        TS.append((ts1,ts2))

        ts1=ts1+1
        ts2=ts1+L-1
        while ts2<=ts[1]:
            if len(targetmolecule)==3:
                fiveprime,threeprime=newaligner(Targetori, ts1, ts2, targetmolecule, domain, accode,skip_alignment=True,domain_coverage=domain_coverage);
            else:
                fiveprime,threeprime=(ts1,ts2)
            DG3.append(series_dG3(fiveprime,threeprime))
            Probe.append(fprobeseq(Targetori,ts1,ts2))
            TS.append((ts1,ts2))
            ts1=ts1+1
            ts2=ts1+L-1
    except FoldTimeLimit:
        if fold_status is None:
            raise
        fold_status['time_limit']=True

    return DG3, TS, Probe

def time_limit_error():
    '''Message for a series that reached the time limit before any probe was evaluated. The series pages print a message holding "ERROR" in red, alone.'''
    return f'ERROR: The folding calculations did not finish within the time limit of {fold_time_budget():g} seconds, so no probe was evaluated. Please try again, or submit a shorter sequence.'

def time_limit_warning(vars,Targetori,ts,L,n_done):
    '''Text added to a series message when the time limit was reached after n_done probes. No semicolon in it: the PHP pages split the output fields on semicolons.'''
    n=ts[1]-ts[0]-L+2
    first_left=ts[0]+n_done
    last_left=ts[1]-L+1
    s=f'<br><br><b><u>WARNING: Time limit reached!</u></b><br>The entry asks for {n} probes, but the folding calculations reached the time limit of {fold_time_budget():g} seconds after {n_done} of them. '
    if first_left==last_left:
        s+=f'The probe with its 5′ end at position {first_left} was not evaluated. To evaluate it, '
    else:
        s+=f'The probes with 5′ ends at positions {first_left} to {last_left} were not evaluated. To evaluate them, '
    s+=f'rerun with a target frame that starts at position {first_left}.'
    if len(vars['targetmolecule'])!=3:
        s+=f' With target molecule = Other, the entire submitted sequence ({len(Targetori)} nt) is folded for each probe, which takes longer for long sequences.'
    return s

def writeAndPlot(DG,TS,Probe,accode,n):
        #Writing
        with open('userFiles/dg'+str(n)+'series_'+accode+'.csv', 'w') as file:
            file.write("5' end position,3' end position,Probe sequence,deltaG"+str(n)+" (kcal/mol)\n")
            for i in range(len(DG)):
                file.write(f"{TS[i][0]},{TS[i][1]},{Probe[i]},{DG[i]}\n")
        
        # Plotting
        x = [str(int(ts[0])) for ts in TS]
        y = [round(val,1) for val in DG]
        plt.figure()
        
        plt.plot(x, y, color='orange', linewidth=1)
        plt.scatter(x, y, color='red', s=20)
        
        plt.xlabel("5' end", fontweight='bold')
        plt.ylabel("ΔG°"+str(n)+" (kcal/mol)", fontweight='bold')
        
        step = 1 if len(x) <= 25 else 2  
        tick_positions = range(0, len(x), step)
        tick_labels = [x[i] for i in tick_positions]
        plt.xticks(ticks=tick_positions, labels=tick_labels, rotation=90)

        plt.grid(True, axis='both')  # ensure grid matches all ticks
        plt.tight_layout()
        plt.savefig('userFiles/dg'+str(n)+'plot_'+accode+'.png')
        plt.close()        
    
    