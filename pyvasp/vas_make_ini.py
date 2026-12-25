#!/home/joonho/anaconda3/bin/python
### versin 1.1 by J. Park
### 2018.4.2 makes input files by option -s(POSCAR) -p(POTCAR) -k(KPOINTS) -i(INCAR)
### incar is not ready
### 2019.10.25 update
### 2021.05.07 update for EE
### 2023.04.11 poscar canbe put by prefix: if not make dir, poscar is skipped

import argparse
import glob
import os, sys
import shutil
import re
import string
from common     import *
from vas_qsub   import QueueConfig, add_hangang_options, hangang_queue_from_args, qsub_command
from libcluster import detect_cluster
from libvas     import *
from libposcar  import get_poscar, get_dnames4pos, pos2dirname
from libincar   import (modify_incar_bykv, add_inckv_bysubjob,
                        configure_parallelization_for_cluster)
from libstr     import li2str, li2dic

home = os.environ['HOME']
pseudo_pot={'new':'Pot-new', 'potpaw-pbe-new':'Pot-new', 'old':'pot-old', 'potpaw-pbe-old':'pot-old'}
global pwd, ini_dvasp

def submit_vasp_job(dirname, queue=None, option=None, vasp_exe=None, lkisti=None, Lrun=None, cluster=None):
    return qsub_command(dirname, queue=queue, option=option, vasp_exe=vasp_exe, lkisti=lkisti, Lrun=Lrun, cluster=cluster)

def expand_poscar_patterns(poscar_args):
    """Expand shell-style POSCAR patterns passed quoted to -s."""
    poscars = []
    for poscar_arg in poscar_args:
        if glob.has_magic(poscar_arg):
            matches = sorted(glob.glob(poscar_arg))
            if not matches:
                print(f"ERROR: pattern {poscar_arg} does not match any POSCAR")
                sys.exit(101)
            poscars.extend(matches)
        else:
            poscars.append(poscar_arg)
    return poscars


def get_neb_dnames(poscars):
    """Derive NEB directory names, replacing a terminal 'ini' with 'neb'."""
    dnames = []
    for poscar in poscars:
        dirname = pos2dirname(poscar)
        if dirname.endswith('ini'):
            dirname = '{}neb'.format(dirname[:-3])
        elif not dirname.endswith('neb'):
            dirname = '{}neb'.format(dirname)
        dnames.append(dirname)
    return dnames

#    copy {poscar} to POSCAR at cwd
def get_potcar(pot,atoms):
    potfiles=[]
    potdir = ini_dvasp + '/' + pseudo_pot[pot]
    files = os.listdir(potdir)
    #print 'atoms are ', atoms
    for atom in atoms:
        d_tag = 'No'
        for f1 in files:
            st_list = f1.split('_')     # atomic potcar file name is delimited by '_'
            if len(st_list) >= 1:
                if st_list[-1] == atom:
                    d_tag = 'Yes'
            if d_tag == 'Yes':                  
                potfiles.append(f1)
                break
        if d_tag == 'No':
            print("atom %s is not detected" % atom)
            exit(32)
    comm = 'cat '            
    for potfile in potfiles:
        fname = potdir + '/' + potfile
        comm += fname + ' '
    comm += ' > POTCAR'
    os.system(comm)
    print('POTCAR is combined from atoms ', atoms)

    return 0    

def get_incar(ifile):
    dic = {}
    make_incar(dic, ifile)
    print('INCAR is made from %s' % ifile)

    return 0
################# 1       2        3       4         5        6     7           8         9        10      11    12 13 14   15   16  
def make_vasp_dir(job, subjob, poscars, apotcar, job_options, kpoints, incar, incopt, dirnames, option, allprepared, iofile, queue, vasp_exe, lkisti, Lrun, cluster=None):
    '''
    job/subjob  sp/
                    kp,
                    mag     read INCAR.spmag
                md
                    nve, NVT: heat, cool 
    poscars     list of poscar
    apotcar
    job_options dictionary of job-dependent inputs:
                NEB: {'final_poscar': str, 'nimages': int}
                ZPE: {'atoms': list}
                pseudo: {'pseudo_h': list}
    kpoints     list of 3 digits (str)
    incar
    dirnames
    option
    allprepared
    '''
    global ini_dvasp, pwd

    if job == 'neb':
        poscar_fin = job_options.get('final_poscar')
    elif job == 'pseudo':
        if job_options.get('pseudo_h'):
            hpp_list = job_options['pseudo_h']
    elif job == 'zpe':
        atoms = job_options.get('atoms')

    ### 0. obtain default vasp repository
    ini_dvasp = get_vasp_repository(cluster)
    pwd = os.getcwd()
    #if not os.path.isfile(poscars[0]):
    #    print(f"can't find POSCAR")
    #    sys.exit(1)
    print(f"{poscars} {dirnames}")
    for poscar, dirname in zip(poscars, dirnames):
        print(f"target directory {dirname}")
        ### 1.1 make work_dir
        #q = f'will you make dir? {dirname}'
        #if yes_or_no(q):
        ### kpoins are input one by one
        #if Lktest:
        #    dirname += 'k' + li2str(kpoints)
        #print(f"dirname {dirname} in function {whereami()}()")
        if not os.path.isfile(poscar):
            print(f"ERROR: {poscar} doesnot exist for POSCAR")
            sys.exit(101)
        if not os.path.isdir(dirname):
            com1 = "mkdir " + dirname
            print(com1)
            os.system(com1)
        #### if dir exists
        else:
            q = f"{dirname} exists: want to overwrite?"
            #if Lrun or  yes_or_no(q):
            ### overwrite
            if Lrun and ('a' in Lrun or 'o' in Lrun):
                pass
            ### No modification & sumbit and go to next ele in for-loop
            elif Lrun and 's' in Lrun:
                s = submit_vasp_job(dirname, queue=queue, option=option, vasp_exe=vasp_exe, lkisti=lkisti, Lrun=Lrun, cluster=cluster)
                print(f"Job {dirname}  was submitted without modification")
                continue
            ### overwrite or not
            elif yes_or_no(q):
                pass
            ### stop for this directory
            else:
                print("skip overwriting")
                print("Go to next poscar")
                continue
        ### overwrite continues
        ### 1.2 Copy POSCAR
        try :
            os.path.isfile(poscar)
            com = f"cp {poscar} {dirname}/POSCAR"
            print(f"{com}")
            os.system(f'{com}')
        ### this except is not working: OSError
        except FileNotFoundError :
            print(f"cannot find {poscar}")
            sys.exit(11)
        #else:
        #    print("POSCAR error")
        #    sys.exit(12)
            
        
        ### 2. get KPOINTS
        ### use kp inputs, if KPOINTS ready, KPOINTS.job, make KPOINTS file
        q = 'will you make KPOINTS?'

        if kpoints and len(kpoints) == 1 and os.path.isfile(kpoints[0]):
            com = f'cp {kpoints[0]} {dirname}/KPOINTS'
            os.system(f'{com}')
            print(f"designated {kpoints[0]} was copied to {dirname}/KPOINTS")
        elif job and os.path.isfile(f"KPOINTS.{job}"):
            com = f'cp KPOINTS.{job} {dirname}/KPOINTS'
            os.system(f'{com}')
            print(f"{com}")
        elif allprepared:
            com = f'cp KPOINTS {dirname}'
            os.system(f'{com}')
            print(f"KPOINTS in cwd was copied to {dirname}")
        elif kpoints:
            if len(kpoints) == 3 and kpoints[0] == '1' and kpoints[1] == '1' and kpoints[2] =='1':
                kpoints = []
                kpoints.append('g')
            if len(kpoints) == 3: 
                method = "MH"
            if len(kpoints) == 1 and kpoints[0] == 'g':
                kpoints = "1  1  1"
                method = "gamma"
            make_kpoints(kpoints, method)
            com = f'cp KPOINTS {dirname}'
            os.system(f'{com}')
            print(f"KPOINTS was made and copied to {dirname}")
        elif yes_or_no(q):
            q = 'input nummber of kpoints: [gamma|3 digits such as "4 4 1" ]? '
            kp_in = get_answers(q)
            if re.match("g", kp_in, re.IGNORECASE) :
                method = "gamma"
                kps = "1  1  1"
            else:
                lkp = kp_in.split()
                if len(lkp) == 3:
                    method = 'MH'
                    kps = kp_in
                    print('default is MH')
                else:
                    print(f"input error for KPOINTS: {lkp} of length {len(lkp)}")
                    exit(11)
            print(kps, method)
            make_kpoints(kps, method)
            com = f'cp KPOINTS {dirname}'
            os.system(f'{com}')
            print(f"KPOINTS was made and copied to {dirname}")
        else:
            com = f'cp KPOINTS {dirname}'
            os.system(f'{com}')
            print("Use wdir KPOINTS")

        ### 3. get INCAR :: use make_incar.py
        if job:
            jobname = job
            if subjob:
                jobname += subjob

        incar_repo=f"{ini_dvasp}/INCAR.{job}"
        ### 3.1 Use inserted INCAR by -i option
        if incar and os.path.exists(incar):
            if os.path.isfile(incar):
                f_incar = incar
            elif os.path.isdir(incar):
                f_incar = incar + '/INCAR'
        ### 3.2 if job exists, use INCAR.job or INCAR.job{subjob}
        elif os.path.isfile(f"INCAR.{jobname}"):
            f_incar = f"INCAR.{jobname}"
        elif os.path.isfile(f"INCAR.{job}"):
            f_incar = f"INCAR.{job}"
            
        ### 3.3 if INCAR is prepared in wdir
        elif allprepared and os.path.isfile("INCAR"):
            print(f"INCAR in cwd will be used")
            f_incar = 'INCAR'
        else:
            print("Error:: cannot find INCAR in job {job} and subjob {subjot}")
            sys.exit()

        print(f"base INCAR selected: {f_incar}")

        ### Add incopt
        if incopt:
            if type(incopt) != dict: 
                print(f"1st change of incopt by -io {incopt}")
                incopt = li2dic(incopt)

        # Keep the INCAR and generated image directories consistent.  VASP's
        # IMAGES is the number of intermediate images; endpoints are extra.
        if job == 'neb':
            if incopt is None:
                incopt = {}
            incopt['IMAGES'] = job_options['nimages']

        ### subjob for MD: cool, heat, quench
        if 'md' in job:
            if subjob:
                print(f"Add more INCAR KW for {subjob} if not specified in incopt {incopt}")
                add_inckv_bysubjob(job, subjob, incopt)
                #print(f"incopt after add_inckv_bysubjob {incopt}")
            else:
                if incopt:
                    if 'TEBEG' in incopt.keys() or 'TEEND' in incopt.keys():
                        if job == 'mdnve':
                            print(f"job {job} is not compatable with TEBEG -> try again")
                            sys.exit(30)
                        if float(incopt['TEBEG']) > float(incopt['TEEND']):
                            if not 'NSW' in incopt.keys():
                                #print(f'if {incopt['TEBEG']} > {incopt['TEEND']}, quench will run in 1 ps')
                                incopt['NSW'] = 1000
        ### though job != 'md', incopt would work
        if incopt:
            base_incar = f_incar
            modify_incar_bykv(f_incar, incopt, outf='INCAR.new', mode='m')
            f_incar = 'INCAR.new'
            print(f"INCAR options applied: {base_incar} -> {f_incar}")

        ### Apply server-specific parallel settings after all other INCAR edits.
        f_incar = configure_parallelization_for_cluster(
            f_incar, cluster, outf='INCAR.server'
        )

        com = f'cp {f_incar} {dirname}/INCAR'
        os.system(f'{com}')
        print(f"{f_incar} was copied to {dirname}/INCAR")

        ###### 6. make POTCAR; job=neb: cp POSCAR_fin, extract NIMAGES
        ### {wdir} NEB: cp POSCAR_fin
        if job == 'neb':
            if poscar_fin:
                s = f'cp {poscar_fin} {dirname}/POSCAR_fin'
                os.system(s)
                print(f"{poscar_fin} is added for final POSCAR")
            else:
                print(f'final POSCAR is required by -ja POSCAR_fin')
                sys.exit(99)

        ### {jobdir} NEB: extract nimages from INCAR; Make POTCAR
        os.chdir(dirname)
        if job == 'neb':
            nimages = job_options.get('nimages')
            if nimages is None:
                nimages = modify_incar_bykv('INCAR', ['IMAGES'], mode='e')[0]
            s = f'nebmake.pl POSCAR POSCAR_fin {nimages}'
            if os.system(s) != 0:
                print(f"ERROR: failed to generate NEB images: {s}")
                sys.exit(98)

            # IMAGES counts intermediate structures.  A valid NEB setup must
            # also contain the two endpoints, hence directories 00..IMAGES+1.
            missing_poscars = []
            for image_index in range(int(nimages) + 2):
                image_dir = f"{image_index:02d}"
                image_poscar = os.path.join(image_dir, 'POSCAR')
                if not os.path.isfile(image_poscar) or os.path.getsize(image_poscar) == 0:
                    missing_poscars.append(image_poscar)
            if missing_poscars:
                print("ERROR: incomplete NEB setup; missing or empty POSCAR files:")
                for image_poscar in missing_poscars:
                    print(f"    {image_poscar}")
                sys.exit(97)
            print(f"NEB setup validated: IMAGES={nimages}, directories 00..{int(nimages) + 1:02d}")
        #if not os.path.isfile('POTCAR'):   # to make new POTCAR 
        if cluster == 'kisti':
            s = f"python {home}/sandboxg/pyvasp/genpotcar.py -pp pbe"
        else:
            #s = home + "/sandboxg/pyvasp/genpotcar.py -pp pbe"
            s = "genpotcar.py -pp pbe"
        if 'hpp_list' in locals():
            s += f" -hpp {' '.join(hpp_list)}"
        print(f"{s} in {dirname}")
        os.system(s)
        os.chdir(pwd)
        ##################################################
        ### if Lrun == n, pass but None asks in qsub_command
        if Lrun and 'n' in Lrun:
            pass
        else:
            s = submit_vasp_job(dirname, queue=queue, option=option, vasp_exe=vasp_exe, lkisti=lkisti, Lrun=Lrun, cluster=cluster)

    return 0            

def main():
    '''
    subjob default = None for MDnev
            job = kp: 
    '''
    parser = argparse.ArgumentParser(description='prepare vasp input files: -s for POSCAR -p POTCAR -k KPOINTS and -i INCAR')
    parser.add_argument('-j', '--job', default='opt', choices=['pchg','chg','md','nnff','mdnve','nnffnve', 'ini','zpe','mol','wav','opt','copt','sp','noD','fake','kp','neb','pseudo'], help='inquire for each file')
    parser.add_argument('-sj', '--subjob', choices=['sp','mag','cool', 'heat','quench', 'kp'], help='sp for fake and others for md')
    parser.add_argument('-n', '--ndirs', default=5, type=int, help="number or dirs to make")
    ### POSCARs
    gposcar = parser.add_mutually_exclusive_group()
    gposcar.add_argument('-s', '--poscar', nargs='+', help='poscars or shell-style glob patterns, e.g. "POSCAR.HfSe2L1O36Hfcn*"')
    gposcar.add_argument('-p', '--prefix', help='select POSCAR using prefix lists for module common')
    ###
    parser.add_argument('-si', '--idposcar', nargs='+', help='in case poscar has index')
    parser.add_argument('-pot', '--potcar', choices=['new','potpaw-pbe-new','old','potpaw-pbe-old','potpaw-gga'], help='pseudo potential directory: ')
    parser.add_argument('-k', '--kpoints', nargs='+', help='KPOINTS file, k-point mesh kx ky kz, or g for gamma')
    ### job dependent inputs
    #jobargs = parser.add_mutually_exclusive_group(title='job dependent arguments')
    parser.add_argument('-ja', '--jobadds', nargs='+', help='job-dependent inputs; see -u/--usage')
    parser.add_argument('-ni', '--nimages', default=8, type=int, help='number of images for NEB only (default: 8)')
    #jobargs.add_argument('-a', '--atoms', nargs='+', help='list of atoms for what?')
    #jobargs.add_argument('-sf', '--poscar_final',  help='for job=neb, input additional poscar')
    #jobargs.add_argument('-hpp', '--pseudoH', nargs='*', help='include pseudo H list ')
    ### KP tests
    g_ktest = parser.add_argument_group(title='KP tests')
    g_ktest.add_argument('-kd', '--kdim', default=3, type=int, choices=[1,2,3], help='input series of k-points [kx, ky, kz]*3')
    g_ktest.add_argument('-kps', '--kpoints_test', nargs='*', type=int, help='input series of k-points [kx, ky, kz]*3')
    ### toggle default: unset in the bare dir, set to j when INCAR.job exists
    parser.add_argument('-i', '--incar', help='in the order of designated_INCAR, INCAR.job,INCAR, dirname/INCAR]')
    parser.add_argument('-io', '--incar_option', nargs='*', help='to modify input INCAR]')
    parser.add_argument('-f', '--iofile', default='incar.key', help='only read file is possible')
    parser.add_argument('-d', '--dnames', nargs='+', help='get directory name')
    parser.add_argument('-al', '--all', action='store_true', help="prepared in job dir if not -s, -p, -k, -i")
    ### Running option
    g_run = parser.add_argument_group(title='Running options')
    g_run.add_argument('-ra', '--run_all', action='store_true', help="without asking")
    g_run.add_argument('-r', '--run', choices=['a','o','on','s','k'], help="o:overwrite run,on:overwrite stop,s:just submit,k:test input")

    ### VASP executable
    g_vasp  = parser.add_argument_group(title='VASP executable')
    g_vasp.add_argument('-e', '--executable', choices=['gamma','g','xyrelax','std','gam','ncl'], help='VASP executable variant')
    ### PBS arguments
    qsub = parser.add_argument_group(title='QUEUE')
    qsub.add_argument('-x', '--xpartition', type=int, help="partition in platinum")
    qsub.add_argument('-N', '--nnode', type=int, help="number of nodes, can be used to calculate total nproc")
    qsub.add_argument('-np', '--nproc', type=int, help="MPI ranks, total for Pt and per node for Nurion/Hangang")
    qsub.add_argument('-o', '--option', choices=['opt','mem','long','ml'], help="error,exe; 'opt':converge, 'mem': lack, 'longnnn':long queue, 'ml':ML")
    add_hangang_options(qsub)
    parser.add_argument('-u', '--usage', action='store_true', help='print job-dependent argument usage')
    args = parser.parse_args()

    if args.usage:
        print("""Job-dependent inputs (-ja/--jobadds):
  neb    -ja FINAL_POSCAR -ni NIMAGES
          FINAL_POSCAR is the final NEB structure.
          -ni/--nimages defaults to 8.
  pseudo -ja PSEUDO_H [PSEUDO_H ...]
          Values passed to genpotcar.py as pseudo-hydrogen potentials.
  zpe    -ja ATOM [ATOM ...]
          Atom list for the ZPE calculation.

Examples:
  vas_make_ini.py -j neb -s POSCAR.ini -ja POSCAR.fin -ni 8
  vas_make_ini.py -j pseudo -s POSCAR -ja 0.66 1.33
  vas_make_ini.py -j zpe -s POSCAR -ja 1 2 3

Internally these values are converted to a job_options dictionary before
being passed to make_vasp_dir().""")
        return 0

    job_options = {}
    if args.job == 'neb':
        if not args.jobadds:
            parser.error("-j neb requires -ja FINAL_POSCAR")
        if len(args.jobadds) != 1:
            parser.error("-j neb accepts only FINAL_POSCAR after -ja; use -ni for NIMAGES")
        if args.nimages < 1:
            parser.error("-ni/--nimages must be at least 1 for NEB")
        job_options['final_poscar'] = args.jobadds[0]
        job_options['nimages'] = args.nimages
    elif args.job == 'pseudo':
        job_options['pseudo_h'] = args.jobadds
    elif args.job == 'zpe':
        job_options['atoms'] = args.jobadds

    ### running option
    if args.run_all:
        Lrun = 'a'
    elif args.run:
        Lrun = args.run
    else:
        Lrun = None

    pwd = os.getcwd()
    cluster = detect_cluster()
    queue = None
    if cluster == "pt":
        if not args.xpartition or not args.nnode:
            parser.error("Need -x/--xpartition and -N/--nnode on pt cluster")
        queue = QueueConfig(args.xpartition, args.nnode, args.nproc)
    elif cluster == "hangang":
        queue = hangang_queue_from_args(args, images=job_options.get('nimages', 1))
    elif cluster == "kisti" and args.job == 'neb':
        # VASP divides MPI ranks over IMAGES (the intermediate images).  On
        # KISTI, interpret -N as nodes per image and override the PBS resource
        # line with: select = nimages * nodes_per_image.
        nimages = job_options.get('nimages', 8)
        nodes_per_image = args.nnode or 4
        nproc_per_node = args.nproc or 40
        queue = QueueConfig(0, nimages * nodes_per_image, nproc_per_node)
    ### POSCARs and DIRECTORYs are abtained here and passed to make_vasp_dir()
    ### Apply dirnames to run fake job in KISTI
    job = args.job              # to pass job to function
    subjob = args.subjob
    lkisti = None
    if job == 'kp':
        job = 'sp'
        subjob = 'kp'

    vas_executable = None
    if args.executable:
        vas_executable =  args.executable
    else:
        if args.kpoints and 'g' in args.kpoints:
            vas_executable = 'gamma'

    ### JOB = FAKE
    if job == 'fake':
        job = subjob
        ### not perfect
        if args.poscar:
            inposcar = args.poscar[0]
        else:
            if os.path.isfile('POSCAR'):
                inposcar = 'POSCAR'
            else:
                print("input poscar or make POSCAR in wdir")
                sys.exit(0)

        if args.dnames:
            if len(args.dnames) == 1:
                dirnames = []
                poscars  = []
                dname = args.dnames[0]
                ### make the poscars and args.dnames same for fake job in kisti 
                for a in list(string.ascii_lowercase)[:args.ndirs]:
                    dirnames.append(f"{dname}{a}")
                    # if
                    poscars.append(inposcar)
            else:
                poscars = args.dnames
        else:
            print("-j fake requires -d dnames")
            sys.exit(1)
    ### Normal JOBS: dirnames = list
    elif args.poscar:
        poscars=expand_poscar_patterns(args.poscar)
        if args.dnames:
            dirnames = args.dnames
        elif job == 'neb':
            dirnames = get_neb_dnames(poscars)
        else:
            dirnames = get_dnames4pos(poscars)     # get dirname from POSCAR.name
    elif args.prefix:
        prefix0='POSCAR.'+args.prefix
        prefixes=[prefix0]
        print(f"{prefixes}")
        poscars = get_files_prefix(prefixes, pwd)
        if args.dnames:
            dirnames = args.dnames
        elif job == 'neb':
            dirnames = get_neb_dnames(poscars)
        else:
            dirnames = get_dnames4pos(poscars)

    print(poscars)
    print(dirnames)
    if Lrun and 'k' in Lrun:
        print("stop before function")
        sys.exit(10)
    if len(poscars) != len(dirnames):
        print(f"poscar {len(poscars)} != directory {len(dirnames)}")
        sys.exit(11)
    #sys.exit(0)

    

    ### for kpoints-scan
    #if args.kp_test:
    if subjob == 'kp':
        lkisti = 'kp'
        kparray = np.array(args.kpoints_test)
        kps = kparray.reshape([-1,args.kdim])       # shape = n * 2 [ [1, 3], [2,2], [2, 3], ...] fir kdim=2
        for kp in kps:
            dname=[]
            if kp.size == 1:
                kp_in=[kp[0], kp[0], kp[0]]
            elif kp.size == 2:                      # [1, 3].size = 2
                kp_in=[kp[0], kp[1], 1]
            elif kp.size == 3:
                kp_in = list(kp)
            print(kp_in)
            kp_str = list(map(str, kp_in))
            dirname = dirnames[0]+'k'+li2str(kp_in)
            print(f"kp_string {kp_str}, dirname {dirname} in function {whereami()}()")
            dname.append(dirname)  # dname is string
            ##########     1      2        3         4            5         6            7             8          9        10           11          12            13               14        15              16          17         18
            make_vasp_dir(job, subjob, poscars, args.potcar, job_options, kp_str, args.incar, args.incar_option, dname, args.option, args.all, args.iofile, queue, vas_executable, lkisti, Lrun, cluster=cluster)
    else:
        ##########     1      2        3         4              5            6            7             8               9        10           11          12            13               14        15              16            17         18
        make_vasp_dir(job, subjob, poscars, args.potcar, job_options, args.kpoints, args.incar, args.incar_option, dirnames, args.option, args.all, args.iofile, queue, vas_executable, lkisti, Lrun, cluster=cluster)
    return 0

if __name__ == '__main__':
    main()
