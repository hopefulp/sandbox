#!/home/joonho/anaconda3/bin/python
### versin 1.1 by J. Park
### 2018.4.2 makes input files by option -s(POSCAR) -p(POTCAR) -k(KPOINTS) -i(INCAR)
### incar is not ready
### 2019.10.25 update

import argparse
import os, sys
import shutil
import re
from common import *
from libposcar import get_poscar
from vas_qsub import QueueConfig, add_hangang_options, hangang_queue_from_args, qsub_command
from libcluster import detect_cluster
from libvas  import *
from incar_change import change_incar_byjob
from libincar import modify_incar_bykv

### vasp input order
### inputs = [args.poscar, args.kpoints, args.potcar, args.incar]
def make_vas_d2d(odir, ndir, job, inputs, files, queue, option=None, vasp_exe=None, lkisti=None, Lrun=None, cluster=None):

    if not os.path.isdir(odir):
        print(f"there is not {odir} directory, then, stop")
        sys.exit(11)

    vin_order = ['POSCAR', 'KPOINTS', 'POTCAR', 'INCAR']
    pwd = os.getcwd()
    if inputs[3] and inputs[3] =='lda':
        pp = 'lda'
    else:
        pp = 'gga'
  
    ### 1. POSCAR
    #get_poscar(poscar, job='new', sub=1)    #1 for CONTCAR

    vinputs = []
    for i, inp in enumerate(inputs[:len(vin_order)]):
        vin_old = f"{odir}/{vin_order[i]}"
        if inp:
            vin = inp
        elif i == 0 and job == 'cont':
            vin = f"{odir}/CONTCAR"
            if not os.path.isfile(vin):
                raise FileNotFoundError(vin)
        elif os.path.isfile(vin_old):
            vin = vin_old
        else:
            vin = None
            print(f"there is no {vin_order[i]}")
        vinputs.append(vin)

    ### Make ndir
    if os.path.isdir(ndir):
        print(f"overwrite {ndir}")
    else:
        s = f"mkdir {ndir}"
        os.system(s)
        print(f"directory {ndir} was made")

    ### copy files
    for i, vin in enumerate(vinputs):
        if vin:
            s = f"cp {vin} {ndir}/{vin_order[i]}"
            os.system(s)
            print(f"{s}")
        else:
            if i == 2:
                s = f"genpotcar.py -pp {pp}"
                os.chdir(ndir)
                os.system(s)
                os.chdir(pwd)
                print(f"POTCAR was generated in {ndir} with {pp}")
    ### Extra files for Continous Job: CHGCAR, WAVECAR
    if files:
        for f in files:
            s = f"cp -P {odir}/{f} {ndir}"
            os.system(s)
            print(f"{odir}/{f} was copied to {ndir}")
    ### copy subdirectiry with only POSCAR
    if job and 'neb' in job:
        subfiles = os.listdir(odir)
        #print(f"old dir: {subfiles}")
        ### f dirname: 00 01 02 ...
        for f in subfiles:
            if f.isdecimal() and os.path.isdir(f"{odir}/{f}"):
                os.makedirs(f"{ndir}/{f}", exist_ok=True)
                contcar = f"{odir}/{f}/CONTCAR"
                if 'cont' in job and os.path.isfile(contcar) and os.path.getsize(contcar):
                    pos = contcar
                else:
                    pos = f"{odir}/{f}/POSCAR"
                shutil.copyfile(pos, f"{ndir}/{f}/POSCAR")
            ### copy ini and fin POSCAR in neb directory
            elif re.search('POSCAR', f):
                os.system(f"cp {odir}/{f} {ndir}")
        os.chdir(ndir)
        change_incar_byjob('INCAR', 'cont', outf='INCAR')
        os.chdir(pwd)

    if len(inputs) > len(vin_order) and inputs[len(vin_order)]:
        incar_path = os.path.join(ndir, 'INCAR')
        updated = modify_incar_bykv(incar_path, inputs[len(vin_order)], outf=incar_path + '.updated')
        os.replace(updated, incar_path)

    ### run?
    #run_vasp(ndir, xpart, nnode, np, option)
    s = qsub_command(ndir, queue=queue, option=option, vasp_exe=vasp_exe, lkisti=lkisti, Lrun=Lrun, cluster=cluster)
    return 0        
            
                
def main():
    parser = argparse.ArgumentParser(description='make directory from other directory ')
    parser.add_argument('odir', help='copy from old dir')
    parser.add_argument('ndir', help='mkdir and cp')
    parser.add_argument('-j', '--job', choices=['lda','hybrid','md','mol','kp','ini','cont','neb','nebcont'], help='inquire for each file')
    parser.add_argument('-s', '--poscar', help='designate POSCAR')
    parser.add_argument('-p', '--potcar', help='designate POTCAR')
    parser.add_argument('-i', '--incar',  help='designate INCAR')
    parser.add_argument('-io', '--incar_option', nargs='*', help='to modify input INCAR]')
    parser.add_argument('-k', '--kpoints', help='designate KPOINTS')
    parser.add_argument('-f', '--files', nargs='*', help='copy more files')
    qsub = parser.add_argument_group(title='qsub')
    qsub.add_argument('-x', '--partition',  type=int, help='partition number in qsub')
    qsub.add_argument('-N', '--nnode',      type=int, help='number of nodes in qsub')
    qsub.add_argument('-np', '--nproc',     type=int, help='MPI ranks, total for Pt and per node for Hangang')
    #qsub.add_argument('-m', '--hmem', action='store_true', help='in case large supercell, use half of memory')
    qsub.add_argument('-o', '--option', choices=['long', 'mem'], help='option for qsub command line input')
    add_hangang_options(qsub)
    parser.add_argument('-u', '--usage',   action='store_true', help='print usage')

    args = parser.parse_args()
    if args.incar_option and len(args.incar_option) % 2:
        parser.error("-io expects INCAR key/value pairs")
    inputs = [args.poscar, args.kpoints, args.potcar, args.incar, args.incar_option]

    cluster = detect_cluster()
    queue = None
    if cluster == "pt":
        if not args.partition or not args.nnode:
            parser.error("Need -x/--partition and -N/--nnode on pt cluster")
        queue = QueueConfig(args.partition, args.nnode, args.nproc)
    elif cluster == "hangang":
        queue = hangang_queue_from_args(args)

    if args.usage:
        print(f"neb::\
                \n\t{__file__.split('/')[-1]} {args.odir} {args.ndir}  -j [neb|nebcont] ")
        sys.exit(1)

    #make_vas_d2d(args.odir, args.ndir, args.job, inputs, args.files, args.partition, args.nnode, args.nproc, args.hmem)
    make_vas_d2d(args.odir, args.ndir, args.job, inputs, args.files, queue, option=args.option, cluster=cluster)
if __name__ == '__main__':
    main()
