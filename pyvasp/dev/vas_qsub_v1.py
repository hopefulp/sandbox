#!/home/joonho/anaconda3/bin/python

from libvas import get_hostname
from server_env import nXn
import sys
import re
import os
import subprocess
from common import yes_or_no
from parsing import startnum
hostname = get_hostname()

### dataclass for queue
from dataclasses import dataclass
@dataclass
class QueueConfig:
    partition:  str
    nnode:      int
    nproc:      int


### Now this is being depricated
def run_vasp(dirname, qx, qN, np, option=None):
    #print(f'qx {qx} and qN {qN} in run_vasp()')
    if get_hostname()=='pt' and ( not qx or not qN):
        qx, qN = get_queue_pt(qx=qx)

    s = qsub_command(dirname,X=qx,nnode=qN,np=np, option=option)
    print(s)
    if yes_or_no("Will you run vasp?"):
        os.system(s)
    return 0

def get_queue_pt(qx=None):
    '''
    obtain empty queue and nodes: convert linux function to python
    '''
    s = 'pestat'
    popen = subprocess.Popen(s, stdout=subprocess.PIPE, stderr=subprocess.PIPE, shell=True)
    #data = popen.read().strip()
    (stdoutdata, stderrdata) = popen.communicate()
    dataline = stdoutdata.decode('utf-8').split("\n")   # split is not working 
    #sline = '\n'.join(dataline)
    #print(f"{sline}") # nlen {len(dataline)}")
    free_node={}
    for line in dataline:
        linestrip = line.strip()
        if re.match('n', linestrip):
        #    print (f"{line}")
            ele = linestrip.split()
            if ele[1][:2] not in free_node.keys():
                free_node[ele[1][:2]] = 0
            if ele[2] == 'idle':
                print (f"{line}")
                free_node[ele[1][:2]] += 1
    print(f"Idle nodes: {free_node}")
    if qx:
        qname = 'X' + str(qx)
        return qx, free_node[qname]
    else:
        if free_node['X6'] >= 2:
            return 6, free_node['X6'] 
        elif free_node['X5'] >= 2:
            return 5, free_node['X5'] 
        elif free_node['X4'] >= 3:
            return 4, free_node['X4']
        elif free_node['X3'] >= 4:
            return 3, free_node['X3']
        elif free_node['X2'] >= 20:
            return 2, free_node['X2']
        else:
            return 1, free_node
### directly called from vas_make_ini
def qsub_command(ndir, queue=None, option=None, vasp_exe=None, lkisti=None, Lrun=None):
    '''
    qsub_command의 Docstring
    
    :param ndir: 설명
    :param queue: dict for 'partition' -> X1...X6, 'nnode': # node (int), 'nproc': # process
    :param option: 설명
    :param vasp_exe: 설명
    :param lkisti: 설명
    :param Lrun: 설명
    '''
    if queue:
        X = queue['partition']
        nnode = queue['nnode']
        np = queue['nproc']

    if hostname == 'kisti':
        if vasp_exe:
            if 'g' in vasp_exe:
                str_vasp = "-v exe=gam"
            elif 'xy' in vasp_exe:
                str_vasp = "-v exe=xyrelax"
            elif 'ncl' in vasp_exe:
                str_vasp = "-v exe=ncl"
        else:
            str_vasp = ""
        nnode=20
        np=40
        #if not re.search('mem', option) and ( re.search('bd', ndir) or re.search('band', ndir)):
        #    print("Use -m for half nproc for memory problem")
        ### memory lack problem
        if option == 'mem':
            hproc = int(np/2)
            ### due to memory prob for band calculation of large sc, use hmem = np/2
            s = f"qsub -N {ndir} -l select={nnode}:ncpus={np}:mpiprocs={hproc}:ompthreads=1  $SB/pypbs/obsolete/pbs_vasp_kisti_skl.sh"
        ### long queue
        elif option and 'long' in option:
            hour = 96       # as defult for 4 days in KISTI
            if not option.isalpha():
                i = startnum(option)
                hour = option[i:]
            s = f"qsub -N {ndir} -q long -l walltime={hour}:00:00 $SB/pypbs/obsolete/pbs_vasp_kisti_skl.sh"
        elif option == 'opt':
            s = f"qsub -N {ndir} $SB/pypbs/obsolete/pbs_vasp_kisti_sklopt.sh"
        ### for quick run: decrease walltime to fast run in kisti
        elif lkisti == 'kp':
            s = f"qsub -N {ndir} {str_vasp} -l walltime=1:00:00 $SB/pypbs/obsolete/pbs_vasp_kisti_skl.sh"
        else:
            s = f"qsub -N {ndir} {str_vasp} $SB/pypbs/obsolete/pbs_vasp_kisti_skl.sh"
    elif hostname == 'pt':
        if vasp_exe:
            if 'g' in vasp_exe:
                str_vasp = "--export=exe=gam"
                sec_str_vasp = ",=exe=gam"
            elif 'xy' in vasp_exe:
                str_vasp = "--export=exe=xyrelax"
            elif 'ncl' in vasp_exe:
                str_vasp = "--export=exe=ncl"
        else:
            str_vasp = ""

        #if not partition or not nnode:
        #   qx, qN = get_queue_pt(qx=X)
        if np:
            nproc = np
        else:
            nproc = nnode * nXn[X]
        if option == 'mem':
            hproc = int(nXn[X]/2)
            s = f"sbatch -J {ndir} -p X{X} -N {nnode} -c {hproc} --export=hmem=1{sec_str_vasp} /home/joonho/sandbox/pypbs/slurm_sbatch.sh"
        elif option == 'opt':
            s = f"sbatch -J {ndir} -p X{X} -N {nnode} -n {nproc} {str_vasp} /home/joonho/sandbox/pypbs/slurm_sbatch_vaspopt.sh"
        elif option == 'sim':
            s = f"sbatch -J {ndir} -p X{X} -N {nnode} -n {nproc} {str_vasp} /home/joonho/sandbox/pypbs/slurm_sbatch_sim.sh"
        else:
            s = f"sbatch -J {ndir} -p X{X} -N {nnode} -n {nproc} {str_vasp} /home/joonho/sandbox/pypbs/slurm_sbatch.sh"
    else:
        print(f"No qsub command for {hostname}")
        s=''
        sys.exit(10)
    print(s)
    if Lrun or yes_or_no("Will you run in qsub?"):
        os.system(s)
    return s        

if __name__ == '__main__':
    get_queue_pt()

