#!/home/joonho/anaconda3/bin/python

import argparse
import os
import re
from shlex import quote
from common import dir_files, MyClass
from libstr import li2str
import comment_subj
import comment_sys
from server_env import nXn
from datetime import datetime

amp     =   MyClass('amp')
plot    =   MyClass('plot')
ga      =   MyClass('ga')
nc      =   MyClass('nc')
dac     =   MyClass('dac')
slurm   =   MyClass('slurm')
kisti   =   MyClass('kisti')
pbs     =   MyClass('pbs')

user=os.getenv('USER')


### modify input-detail here
### AMP-NODE job
amp_data_type={'interval': '-nt 4000 -ntr 100 -dtype int -dl 1000 1100 1200',
                'interval-te': '-nt 4000 -ntr 100 -dtype int -dl 1000 1100',
                'division': '-nt 4000 -ntr 1000 -dtype div -dl 4 0'}
amp_gaussian_function_param={'log': ' -des gs -pf log10 -pmm 0.05 200 -pn 10 -pmod del', 'pow': ' -des gs -pf powNN -pn 5'}

amp_node_str={ 'noforce': ' -j tr -hl 4 -el 0.001 -fl -0.1  -nc 10',
                'force' : ' -j tr -hl 4 -el 0.001 -fl 0.1 0.04 -nc 10'
                }
amp_node_str_suff=' -hf -g'     # hf: hack force, -g: suppress drawing graph
### AMP-SERVER job
amp_qsub_str={ 'force' : "-pe numa 10 -l mem=3G -v fname=OUTCAR -v pyjob=tr -v hl=4 -v el=0.001 -v tef=force -v fl='0.1 0.04'",
               'noforce': "-pe numa 10 -l mem=3G -v fname=OUTCAR -v pyjob=tr -v hl=4 -v el=0.001 -v tef=force -v fl='-0.1' "
               }
amp_qsub_data_type={'interval':  "-v nt=4000 -v ntr=100 -v dtype=int -v dlist='1000 1100 1200'",
                    'division': "-v nt=4000 -v ntr=1000 -v dtype=div -v dlist='3 0'"
                    }
amp_qsub_gaussian_param={'log': "-v des=gs -v pf=log10 -v pmod=del -v pmm='0.05 200.0' -v pn=10",
                        'pow': "-v des=gs -v pf=powNN -v pn=5"
                        }

### AMP-GET-QSUB job
amp_getqsub_str = { 'noforce': ' -j tr -hl 4 -el 0.001 -fl -0.1', 'force': ' -j tr -hl 4 -el 0.001 -fl 0.1 0.04 -nc 10'}
amp_getqsub_datatype = amp_data_type
amp_getqsub_symmfuncttype = amp_gaussian_function_param


amp.clean       =   "\nCLEAN\
                    \n    clean.py -w amp pbs -a -y\
                    "
amp.statistics  =   "\nSTATISTICS\
                    \n    stat_check.py -st [e|f|ef]\
                    "
amp.ga          =   "\nGA: AMP\
                    \n    ga_amp_run.py -js qsub -nch 12 -hl 7 -nn 15 -np 4\
                    "

amp.analysis    =   "\nAnalysis\
                    \n    Training set: amp-log.txt\
                    \n\tget_TRFrmse NN 2 \
                    \n\tget_TRFrmse NN subdir 2\
                    \n\tget_TRFrmse args in $pyamp/amp_bashfunc.sh\
                    \n\t    null\t: scan all the directory with amp-log.txt and get training results\
                    \n\t    1\t:with one column of value\
                    \n\t    NN[dirname]: prefix or dirname\
                    \n\t    NN 2\t: including directory name\
                    \n\t    use with sort for plot\
                    \n    Test set: test_fstat_acc.txt\
                    \n\tget_TEFrmse NN subdir 2\
                    "
ga.amp          =   amp.ga
ga.dyn          =   "\nGA: Dynamics\
                    \n    ga_dyn_run.py -e 'mllorenz.py' -js node -mi 200000 -nd 160000 -hl 8 -nn 15\
                    \n\tpytorch+gpu coding\
                    \n    GPU: iron, n076\
                    "

pbs.queue       =   f"\tqs = qstat -u {user} ! alias\
                    \n\th5 = watch -d -n 300 'ls -alt' ! to protect the connection in cf. KISTI\
                    \n\thk = watch -d -n 60 'kpy qst.py'\
                    "

slurm.pbs       =   pbs.queue +  "\n\tpe     to get free processes\
                    \n\tpef    to get free nodes\
                    \n\tpestat to see all nodes\
                    \n\tsq: to check pending jobs in each partition\
                    "
slurm.amp       =   " AMP in slurm\
                    \n\t1. amp_jobs.sh fp outcar npartition idata | sh\
                    \n\t    amp_mkdir.py $dname -w amp -j des\
                    \n\t\tprepare pure directory by coping OUTCAR\
                    \n\t\tcalculate 1st data section resulting ampdb's\
                    \n\t1.9 amp_jobs.sh db OUTCARK1000Kdt.5 2 60 | sh\
                    \n\t    Make feature directory such as NN10: serial job in master node\
                    \n\t\tlook up to the 'amp_jobs.sh' to find out the list of features\
                    \n\t\tamp_mkdir.py dirname -w amp -j db\
                    \n\t\t    which makes NNfeature directory\
                    \n\t\tamp_wrapper.py -f $outcar -js sbatch -j tr -qn $dname -p $npart -sf NN$num -dl $ndata  $(expr $ndata + 120) -t db &\
                    \n\t\tsubmit: sbatch -J NN5tr -p X2 -N 1 -n 12 sbatch_tr.csh\
                    \n\t\t    check wrapper code to submit to slurm\
                    \n\t2. amp_jobs.sh db OUTCARK1000Kdt.5 1 | sh\
                    \n\t    Make full db as for all the OUTCAR's\
                    \n\t\tdb outcar npartition\
                    \n\t\tdata list should be given in the script\
                    \n\t3 Training\
                    \n\t    amp_jobs.sh wrapper2 OUTCAR 2 | sh\
                    \n\t\tset dirname symmetry-function inside script\
                    \n\t    comment out idipol in VASP cal for MD, which makes energy pump -> extract positive energy in data preprocessing\
                    "


plot.first      =   "\nPLOT\
                    \n    TRAIN & TEST\
                    \n\tDraw file\
                    \n\t    f2d_plot.py train.dat -pd -xs 2\
                    \n\t    f2d_plot.py train.dat test.dat -pd -t 'TR-100:TE-100'\
                    \n\t\t-pd pandas, -xs xspacing, -xst xspacing type (default:numerically)\
                    \n\tamp_jobs.sh grep\
                    \n\tampplot_dir.py -p NN -t 'Ndata 100 (Gs-pow)'\
                    \n\tampplot_dir.py -p NN -t 'Training Set: Gs-pow' -y tr -yd . Nd300hl2020 Nd500hl2020\
                    \n\tampplot_dir.py -p NN -t 'Test Set    : Gs-pow' -y te -yd . Nd300hl2020 Nd500hl2020\
                    "
nc.build        =   "    BUILD\
                    \n\tnc_build.py build -n graphene -sn rect -sc n m -g -s -o name -fm\
                    \n\t    build, etc\
                    \n\t    -n name [graphene|]\
                    \n\t    -sn subname [hexa,rect,gnrac,gnrzz]\
                    \n\t    -sc size of supercell\
                    \n\t    -g view structure via xcrysden\
                    \n\t    -s save structure\
                    \n\t    -o outfile\
                    \n\t    -fm format [vasp(POSCAR)|\
                    "
dac.build       =   "    Build graphene using nanocore\
                    \n\tSort poscar\
                    \n\t    pos_sort.py POSCAR.NiNi -mv\
                    \n\t\t(loc) pyvasp\
                    \n\t\t-mv write to the input file\
                    "

kisti.shell     =   "\t:: Commands in alias.sh or PYTHONPATH\
                    \n\ttime stamp update:\
                    \n\t    kpy dir_jobs.py -j touch -R\
                    \n\t    find . -type f -name 'To_Be_DELETED*' -delete\
                    \n\t(kpy) to run python\
                    \n\t    kpy to run default python instead of shebang\
                    \n\t    $kpy command.py kisti\
                    \n\t\t: the same as 'python $(which command.py ) kisti\
                    "
kisti.pbs       =   f"\tqst.py : runs 'qstat -f' to see long jobnames\
                    \n\t    $ kpy qst.py\
                    \n{pbs.queue}\
                    "

def show_command(work, subwork, job_submit, jobname, package_job, subjob, inf, keyvalues, nodename, nnode, nproc,\
                nodelist, sftype, dtype, partition, option, nimages, nhl,idata,ndata, mod="gnu"):

    requested_nodes = nnode
    if nnode is None:
        nnode = 4

    ### jname, dirname
    if 'POSCAR' in jobname:
        jname = jobname[7:]
    elif 'CONTCAR' in jobname:
        jname = jobname[8:]
    else:
        jname = jobname

    # vas_make_ini.py uses the same rule for an automatically named NEB dir:
    # POSCAR.<name>ini -> <name>neb, otherwise POSCAR.<name> -> <name>neb.
    if jname.endswith('ini'):
        neb_jname = '{}neb'.format(jname[:-3])
    elif jname.endswith('neb'):
        neb_jname = jname
    else:
        neb_jname = '{}neb'.format(jname)

    # get siesta, vasp input together
    vjob = sjob = package_job   
    sinput = subjob

    if keyvalues:
        kw1 = keyvalues[0]
    ###### make command line in advance
    ### KISTI
    hangang = work in ('vasp', 'hangang')
    def submit(name, *, nodes=nnode, tasks=nproc, time=None, extra='', retry=False, env='', variant=None):
        script = 'hangang_vasp_opt.sh' if retry else 'hangang_vasp_simple.sh'
        options = [f'{env}sbatch', '-J', quote(name)]
        if nodes is not None:
            options.extend(['-N', str(nodes)])
        if variant:
            options.append(f'--export=ALL,variant={variant}')
        if tasks:
            options.append(f'--ntasks-per-node={tasks}')
        if time:
            options.append(f'--time={time}')
        if extra:
            options.append(extra.strip())
        options.append(f'"$SB/scheduler/{script}"')
        return ' '.join(options)

    kisti.vas = ("	Default comment is field=mse;appl=vasp. Submit from the job directory's parent."
                 if hangang else "	(VASP) :: (std, skylake, pbs_vasp.sh --> pbs_vasp_kisti_skl.sh)")
    kisti.vas += f"\n\t\t$ kpy vas_make_ini.py -s {jobname} -al : all prepared except POSCAR"
    kisti.vas += f"\n\t\t$ kpy vas_make_ini.py -s {jobname} -j {vjob}"
    kisti.vas += f"\n\t\t$ kpy vas_make_ini.py -s {jobname} -j {vjob} -al"
    kisti.vas += "\n\t\t$ " + (submit(jname) if hangang else f"qsub -N {jname} $SB/pypbs/pbs_vasp.sh")
    kisti.vas += f"\n\t    :: RERUN Opt for failed opt"
    if hangang:
        kisti.vas += "\n\t\t$ " + submit(jname, retry=True)
    else:
        kisti.vas += f"\n\t\t$ qsub -N {jname} $SB/pypbs/obsolete/pbs_vasp_kisti_sklopt.sh"
    kisti.vas += f"\n\t    :: KPOINTS Sampling"
    kisti.vas += f"\n\t\t$ python $(which vas_make_ini.py) -j kp -s POSCAR -kd 2 -kps 2 1 4 1 6 1 8 1"
    kisti.vas += "\n\t    :: One-hour walltime"
    if hangang:
        kisti.vas += "\n\t\t$ " + submit(jname, time='01:00:00')
    else:
        kisti.vas += f"\n\t\t$ qsub -N {jname} -l walltime=1:00:00 $SB/pypbs/pbs_vasp.sh "
    kisti.vas += f"\n\t    :: SLAB XY-relax"
    kisti.vas += f"\n\t\t$ kpy vas_make_ini.py -s POSCAR.{jname} -j copt -exe xyrelax"
    if hangang:
        kisti.vas += "\n\t\t$ " + submit(jname, nodes=requested_nodes, variant='xyrelax')
    else:
        kisti.vas += f"\n\t\t$ qsub -N {jname} -v crelax=yes $SB/pypbs/obsolete/pbs_vasp_kisti_skl.sh"
    kisti.vas += f"\n\t    :: long"
    if not hangang:
        kisti.vas += f"\n\t\t$ qsub -N {jname} $SB/pypbs/obsolete/pbs_vasp_kisti_skllong.sh"
    if hangang:
        kisti.vas += "\n\t\t$ " + submit(jname, time='96:00:00', extra='-p "$LONG_PARTITION" ')
    else:
        kisti.vas += f"\n\t\t$ qsub -N {jname} -q long -l walltime=96:00:00 $SB/pypbs/obsolete/pbs_vasp_kisti_skl.sh"
    kisti.vas += f"\n\t    :: GAMMA, ncl"
    if hangang:
        kisti.vas += "\n\t\t$ " + submit(jname, nodes=requested_nodes, env='variant=gam ') + '\n\t\t$ ' + submit(jname, nodes=requested_nodes, variant='ncl')
    else:
        kisti.vas += f"\n\t\t$ qsub -N {jname} -v exe=gamma $SB/pypbs/obsolete/pbs_vasp_kisti_skl.sh"
    kisti.vas += f"\n\t    :: MEMORY Issue run half process to save memory usage"
    if not hangang:
        kisti.vas += f"\n\t\t$ qsub -N {jname} -l select=20:ncpus=40:mpiprocs=20:ompthreads=1 $SB/pypbs/obsolete/pbs_vasp_kisti_skl.sh"
    if hangang:
        kisti.vas += "\n\t\t$ " + submit(jname, tasks='"$REDUCED_RANKS_PER_NODE"')
    else:
        kisti.vas += f"\n\t\t$ qsub -N {jname} -l select={nnode}:ncpus=40:mpiprocs={nproc}:ompthreads=1 $SB/pypbs/obsolete/pbs_vasp_kisti_skl.sh"
    if not hangang:
        kisti.vas += f"\n\t\t$ qsub -N {jname} $SB/pypbs/obsolete/pbs_vasp_kisti_skl2.sh"
    if not hangang:
        kisti.vas += f"\n\t\t    pbs_vasp_kisti_skl2 for half use of cpu for memory issue"
    kisti.vas += f"\n\t    :: CONT"
    kisti.vas += f"\n\t\t(mag) $ kpy vas_make_cont.py -s {jobname} -j mag -io MAGMOM \"75*0 4.5 2*1.5\" -cs"
    kisti.vas += f"\n\t\t\t-cs: check server in case job in pt to kisti to remove NPAR"
    kisti.vas += f"\n\t    :: MD"
    kisti.vas += f"\n\t\t(NVE) $ kpy vas_make_ini.py -s {jobname} -j mdnve -k g -d d2510c"
    kisti.vas += f"\n\t\t(NVT) $ kpy vas_make_ini.py -s {jobname} -j md -io TEBEG 1300 TEEND 500 -k g -d HfSe2O3Q"
    if hangang:
        kisti.vas += "\n\t\t(NVT) $ " + submit('HfSe2O3Q', nodes=requested_nodes, env='variant=gam ')
    else:
        kisti.vas += f"\n\t\t(NVT) $ qsub -N {jobname} -v exe=gam $SB/pypbs/obsolete/pbs_vasp_kisti_skl.sh"
    kisti.vas += f"\n\t    :: NEB"
    # VASP divides the total MPI ranks among the NEB images first.  For NEB,
    # On KISTI, vas_make_ini.py detects job=neb, interprets -N/--nnode as
    # nodes per image.  VASP distributes ranks over IMAGES (the intermediate
    # images); the two endpoint directories are not part of this division:
    #     select (total nodes) = nimages * nnode (nodes per image)
    # With mpiprocs ranks per node, each image therefore receives
    # nnode * mpiprocs MPI ranks.  The first command asks whether to submit;
    # the explicit qsub line is also shown for submitting an already prepared
    # (and possibly manually edited) directory later.
    neb_nnode = nimages * nnode
    neb_nproc = nproc or 40
    neb_nproc_option = f" -np {nproc}" if nproc else ""
    kisti.vas += f"\n\t\t$ kpy vas_make_ini.py -s {jobname} -j neb -al -N {nnode}{neb_nproc_option} -ja {option} -ni {nimages}"
    if hangang:
        kisti.vas += "\n\t\t$ " + submit(neb_jname, nodes=neb_nnode)
    else:
        kisti.vas += f"\n\t\t$ qsub -N {neb_jname} -l select={neb_nnode}:ncpus=40:mpiprocs={neb_nproc}:ompthreads=1 $SB/pypbs/obsolete/pbs_vasp_kisti_skl.sh"
    kisti.vas += f"\n\t\t    Total nodes = {neb_nnode}: {nimages} intermediate images * {nnode} nodes/image"
    kisti.vas += f"\n\t\tcf. info_vasp.py -j make for further information"
    kisti.vas += f"\n\t    :: FAKER Job & OVERwrite"
    kisti.vas += f"\n\t\t$ kpy vas_make_ini.py -j fake -s {jobname} -sj {vjob} -al -ra -d d{datetime.now().strftime('%d%H')} -n 6 : more info_vasp.py"
    kisti.vas += f"\n\t\t$ kpy vas_make_ini.py -j fake -s {jobname} -sj {vjob} -al -ra -d d{datetime.now().strftime('%d%H')} -e g -n 6 : gamma"
    kisti.vas += f"\n\t\t(overwrite)"
    kisti.vas += f"\n\t\t$ kpy vas_make_ini.py -j {vjob} -s {jobname} -r on -al -d dnameid : o-overwrite n-not submit job"
    kisti.vas += f"\n\t    :: (OORINano)"
    if hangang:
        kisti.vas += "\n\t\t$ " + submit(jname, env='cat=orr ')
    else:
        kisti.vas += f"\n\t\t$ qsub -N {jname} -v cat='orr' $SB/pypbs/obsolete/pbs_vasp_kisti_skl.sh"
    ### IRON(slurm)
    if not nproc:
        nproc = nnode * nXn[partition]
    if 'dirname' not in locals():
        dirname = jname
    ncpu =  int(nXn[partition]/2)
    jid = '00'
    if '-' in dirname:
        ldirname = dirname.split('-')
        jid = ldirname[1]
    slurm.vas = f"==== Job submission\
            \n\t:: INI\
            \n\t    $ vas_make_ini.py -s {jobname} -j {vjob} -x {partition} -N {nnode} -np {nproc}\
            \n\t    $ vas_make_ini.py -s {jobname} -j {vjob} -x {partition} -N {nnode} -np {nproc} -al : all prepared except POSCAR\
            \n\t    $ vas_make_ini.py -s {jobname} -j {vjob} -sj {subjob} -x {partition} -N {nnode} -np {nproc} -al : in case subjob\
            \n\t    : if submission fails but dir exists\
            \n\t\tsbatch -J {dirname} -p X{partition} -N {nnode} -n {nproc} /home/joonho/sandbox/pypbs/slurm_sbatch.sh\
            \n\t\tsbatch -J {dirname} -p X{partition} -N {nnode} -n {nproc} --export=exe='gam' /home/joonho/sandbox/pypbs/slurm_sbatch.sh\
            \n\t\tsbatch -J {dirname} -p X{partition} -N {nnode} -n {nproc} /home/joonho/sandbox/pypbs/slurm_sbatch_sim.sh\
            \n\t    : to run vasp.5\
            \n\t\tsbatch -J {dirname} -p X{partition} -N {nnode} -n {nproc} --export=v=5 /home/joonho/sandbox/pypbs/slurm_sbatch.sh\
            \n\t    : kpoints sampling\
            \n\t\t$ vas_make_ini.py -j kp -s POSCAR -kd 2 -kps 2 1 4 1 6 1 8 1 -x {partition} -N {nnode}\
            \n\t    : For memory issue\
            \n\t\tsbatch -J {dirname} -p X{partition} -N {nnode} -c {ncpu} --export=hmem=1 /home/joonho/sandbox/pypbs/slurm_sbatch.sh\
            \n\t\tsbatch -J {dirname} -p X{partition} -N {nnode} --ntasks-per-node {ncpu} --export=hmem=1 /home/joonho/sandbox/pypbs/slurm_sbatch.sh\
            \n\t:: CONT job\
            \n\t    $ (cont)vas_make_cont.py -d {dirname} -j {vjob} -x {partition} -N {nnode} -np {nproc}\
            \n\t    $ ( sp) vas_make_cont.py -d {dirname} -j {vjob} -sj {subjob} -x {partition} -N {nnode} -np {nproc}\
            \n\t\t: opt is followed by sp with writing CHGCAR, WAVECAR\
            \n\t\tsbatch -J {dirname}{vjob} -p X{partition} -N {nnode} -n {nproc} /home/joonho/sandbox/pypbs/slurm_sbatch.sh\
            \n\t    $ (chg) vas_make_cont.py -d {dirname} -j {vjob} -sj B -x {partition} -N {nnode} -np {nproc}\
            \n\t\t: CDD (charge density difference) calculates fragment A & B w. frozen geometry\
            \n\t    $ (pchg)vas_make_cont.py -d {dirname} -j {vjob} -x {partition} -N {nnode} -np {nproc}\
            \n\t      (pchg)vas_make_cont.py -d {dirname} -j {vjob} -sj {subjob} -x {partition} -N {nnode} -np {nproc}\
            \n\t    $ (dos) vas_make_cont.py -d {dirname} -j {vjob} -io NEDOS 6000 EMIN -30 EMAX 5 -x {partition} -N {nnode} -np {nproc}\
            \n\t    $ (mag) vas_make_cont.py -d {dirname} -j {vjob} -io MAGMOM '75*0 4.5 2*1.5' -x {partition} -N {nnode} -np {nproc}\
            \n\t\t: input MAGAMOM, ISYM = 0 for symmetry can suppress magnetism in some case\
            \n\t::options\
            \n\t    -J for jobname and dirname\
            \n\t    -p for partition: X1-8, X2-12, X3-20 process\
            \n\t    -N number of nodes\
            \n\t    -n number of total processes: {nproc} <= {nnode} * {nXn[partition]}, which proceed -c\
            \n\t    -c (--cpus-per-task: ncpu/2 per node for memory {ncpu}\
            \n\t    --ntasks-per-node {nXn[partition]/2} in case doesnot know ncpu/node\
            "
    siesta_input = quote(inf)
    siesta_dir = quote(dirname)
    slurm.qtc = f"\
            \n\t:: QTC Atom\
            \n\t    (Two atom dissociation)\
            \n\t    Match with VASP: -q dirname (wdir=cal), -pj (-vj) vasp_job (siesta job=3.alpha) subjob (siesta input)\
            \n\t\tBatch1:\
            \n\t\t    ./batch1-dft.sh  {dirname} X{partition}      : dirname(cal-dir) should match with Makefile\
            \n\t\t    1. make copy      : Makefile makes wdir\
            \n\t\t    2. move to wdir\
            \n\t\t    3. build_struct.py -a H H -rmme 0.7 10 1.06 -np 15 -p H2p    : make geometry-dir\
            \n\t\t\t3.1    make job distribution code for dissociation distance)\
            \n\t\t    4. template/a1_run_dft.sh geometries $caldir $part           : qsub run DFT\
            \n\t\tBatch1b:\
            \n\t\t    ./batch1b.sh  {dirname} X{partition}\
            \n\t\tBatch2:\
            \n\t\t    ./batch2-alpha.sh {dirname} X{partition} {sjob}           : for both the same alpha\
            \n\t\t    ./batch2-alpha.sh {dirname} X{partition} {sjob} {sinput}    : for both different alpha\
            \n\t\t    [0] in case different .ion\
            \n\t\t\tsave dft .ion file\
            \n\t\t\tcopy ion file to all the subdirectory\
            \n\t\t\tmake different {sinput} directory for modified STRUCT.fdf in 1.dft/{sinput}\
            \n\t\t    1. template/a2_make_rcutdir.sh {dirname} {subjob} {sinput}\
            \n\t\t\tmakes subdirectories of r_cut_distance\
            \n\t\t    2. template/a3_run_rcut.sh {dirname} X{partition} {subjob}\
            \n\t\tBatch2b:\
            \n\t\t    ./batch2b.sh {dirname} X{partition} {sjob}    : runs for only 2\
            \n\t\t\tRuns alpha-dft at each dist/{dirname}/r_cut directory\
            \n\t\tAnalysis:\
            \n\t\t    ./dir_job.sh {dirname} run {sjob}    : display all\
            \n\t\t    ./dir_job.sh {dirname} run {sjob} | grep None ; some job submits fail due to fast queue submit\
            \n\t\t\tif there is None, run batch2b\
            \n\t\t    ./dir_job.sh {dirname} run {sjob} | grep minimum > {dirname}.dat      : display all\
            \n\t\tPlots:\
            \n\t\t    (Energy)\
            \n\t\t    mplot_pd.py {dirname}.dat -i 0 -j  3 2 -dl dft '+alpha' -t 'H$_2^+$: DFT+alpha-{jid}' -c b r\
            \n\t\t    (R$_cut$)\
            \n\t\t    mplot_pd.py {dirname}.dat -i 0 -j 1 -xlm 0 5 -ylm 1.5 4 -yl 'r_c [A]' -dl 'r$_{{cut}}$' -t 'H$_2^+$: DFT+alpha-{jid}'\
            \n\t\t    (plane average)\
            \n\t\t    pav2vh.py  directory/SystemLabel.[VH|RHO]\
            \n\t\t\tPAV.txt\
            \n\t\t    mplot_pd.py PAV.txt -yl 'VH [eV]' -t 'VH: alpha -0.5 vs 0.0'\
            \n\t\tDirectory job:\
            \n\t\t    ./dir_job.sh {dirname} job\
            \n\t\t    Options:\
            \n\t\t\t copy : distribute wdir to r_cut directory\
            \n\t\tRepetitive Jobs::\
            \n\t\t    Source modification & apply it to the test directory\
            \n\t\t\t(DFTA_HOME) $ make dist\
            \n\t\t\t(TEST_HOME) $ dir_job.sh {dirname} copy {sjob}\
            \n\t\t    DFT-alpha run at r_c directory\
            \n\t\t\t(TEST_HOME) $ dir_job.sh {dirname} run {sjob}       ! energy analysis shows failed directories\
            \n\t\t\t(TEST_HOME) $ ./batch2b.sh {dirname} X{partition} {sjob}      ! qsub at failed directories\
            "
    


    if nproc != nnode * nXn[partition]:
        print("Warning!! Not using all the processes in the node")

    ###### JOB start 
    if work == 'amp':
        ### modify setting here
        settings = {'force':'force',
                    'dtype': 'interval',
                    'dtype-te': 'interval-te',
                    'gs'   : 'log'
                    }
        print(f"{work}:: in {job_submit}: w. {settings['force']} data:{settings['dtype']} gs:{settings['gs']}-scale ")
        if job_submit == 'node':
            print("Train:\namp_run.py -f OUTCAR", amp_node_str[settings['force']], amp_data_type[settings['dtype']], amp_gaussian_function_param[settings['gs']], amp_node_str_suff)
            print("Test:\namp_run.py -f OUTCAR -j te -nc 10", amp_data_type[settings['dtype-te']], amp_node_str_suff)
            print("\n=== New Method")
            print("amp_wrapper.py -js node [-te] [-c| &] ")
            print("\t -c: for check string but not to submit jobs")
            print("GA")
            print("ga_amp_run.py -js node -nch 8 -hl 10 -nn 10 -np 5 [-c] &")
        elif job_submit == 'qsub':
            print("Structure of script to run multiple amp jobs::\
            \n    amp_jobs.sh wrapper_subdir [| sh]; which runs\
            \n    amp_wrapper.py -js qsub -qn Npn${n}hl20 -sf NN${n} -hl 20 20 -dl 1000 1300 3500 3600 &; which runs\
            \n    make mlet_tr(te).csh and run qsub\
            \n    qsub -N HL44tr -pe numa 8 -l mem=12G mlet_tr.csh\
            \n\tmlet_tr.csh should have -f force to make force_derivative directory\
            ")
            print("AMP JOBS")
            print("    amp_jobs.sh job[wrapper wrapper_subdir grep sh etc]")
            print("\nAMP WRAPPER:: train and test with failed-convergence")
            print(f"\tamp_wrapper.py -js qsub [-j [te|tr|trte]] -qn HL44 [-hl 4 4] [-dl int int]  [-s] [-c] &")
            print(f"\tamp_wrapper.py -js qsub &  !!! all options in the script")
            print("\tamp_wrapper.py -js qsub -j te -qn check &")
            print("\tamp_wrapper.py -js qsub -j tr -qn NN9p2 -dl 360 720 &")
            print("\tamp_wrapper.py -js qsub -sf logpn10max200 -qn HL1010 -hl 10 10 -dl 1000 1100 3500 3600 &")
            print("\tqsub -N HL44tr -pe numa 8 -l mem=12G mlet_tr.csh")
            print("    Water molecule:\
                    \n\tamp_wrapper.py -f w1.extxyz -js qsub -qn wat1pn5 -sf NN5 -hl 10 10 -dl 0 300 900 1000 -nt 1000 &\
                    \n\tamp_wrapper.py -f w1.extxyz -qn wat1pn5 -sf NN5 -hl 10 10 -dl 0 700 900 1000 -nt 1000 &\
                    ")

            print("    DB folder")
            print("\tamp_wrapper.py -js qsub -j tr -qn hl4 -dl 0 400 &")
            print("    DB")
            print("\tdiramp.sh fp | sh")
            print("    TRAIN")
            print("\tamp_jobs.sh wrapper")
            print("\tamp_wrapper.py -js qsub -qn HL1010 -hl 10 10 &")
            print("\t    : queue submit job HL44tr-HL44te consecutively")

            print(amp.ga)
        ### this part is for common
        print(amp.clean)
        print(amp.statistics)
        print(amp.analysis)
        #print("\nAnalysis")
        #print("    get_frmse NN 2 | sort -n -t N -k 3")
        if 'kw1' in locals():
            d_pre=kw1
        else:
            d_pre='ND'
        print(plot.first)
        print("    TEST")
        print(f"\tampplot_stat_dir.py -p {d_pre} -le mse -t 'Energy Training' -k hl")
        print("\t    in case dir scan is hl: -k hl")
        print(f"\tampplot_stat_dir.py -p {d_pre} -le mse -t 'Force (Energy-only training)' -yl '(eV/A)^2' Correlation")
        print(f"\tampplot_stat_dir.py -p {d_pre} -le maxres -t 'Force (Energy-only training)' -yl eV/A")
        print(f"\tampplot_stat_dir.py -p {d_pre} -le mse -t 'Energy (Force-Training)'")
        print(f"\tampplot_stat_dir.py -p {d_pre} -le mse -t 'Force (Force-Training)' -yl '(eV/A)^2' Correlation")
        print(f"\tampplot_stat_dir.py -p {d_pre} -le maxres -t 'Force (Force-Training)' -yl eV/A ")
        print("\tampplot_stat_dir.py -p {d_pre} -le maxres -t 'Force (Force-Training)' -yl \"F\\$_{rmse}\\$ (eV/A)\" \"F\\$_{maxres}\\$ (eV/A)\"")
        print("\tampplot_stat_dir.py -p {d_pre} -le maxres -xl Nparam -t 'Force (Force-Training)' -yl \"F\\$_{rmse}\\$ (eV/A)\" \"F\\$_{maxres}\\$ (eV/A)\"")
        print("\tampplot_stat_dir.py -p NN -le maxres -sd Ndata300 -f f -xl Nparam -t 'Ndata 300 (Gs-pow)' -yl \"F\\$_{rmse}\\$ (eV/A)\" \"F\\$_{maxres}\\$ (eV/A)\"")
        print("\tampplot_stat_dir.py -p nd100i -le mse -t 'Energy (ND=100)' -xl \"Data index\"")
        print("\tampplot_stat_dir.py -p nd100i -le maxres -t 'Force (ND=100)' -yl \"F\\$_{rmse}\\$ (eV/A)\" \"F\\$_{maxres}\\$ (eV/A)\"  -xl 'Data index'")
    elif work == 'qchem':
        if job_submit == 'qsub':
            print("Run Q-Chem")
            print("    N.B.:")
            print("\tv5.1 parallel runs only at skylake@node!!")
            if not nodename:
                print("    qsub_server.py qchem -qj CC6 -i 6-CC-NiFe.in -n 16 -m 3 [-no skylake@node14]")
            else:
                print(f"    qsub_server.py qchem -qj CC6 -i 6-CC-NiFe.in -n 16 -m 3 -no {nodename}")
            print("\tN.B.: qchem parallel 5.1p doesnot run at Node of (haswell)opt, (sandy)slet -> use skylake@node00")
            print("\t-n for nproc, -m for mem")
            print("NBO analysis")
            print("    qcout_nbo.py nbo -f 5-NiFe.out -a C O O Ni P P Fe P P N -g C O O")

    elif work == 'ga':
        print(ga.amp)
        print(ga.dyn)

    ### run VASP in SLURM
    elif work == 'slurm':
        print(f"Usage for {work}")
        print(f"\tnproc {nproc} = nnode {nnode} * nproc/node_partition {nXn[partition]}")    
        print(f"\t {os.path.basename(__file__)} {work} -j vasp -qn dirname -p {partition} -N {nnode} -n {nproc}")
        print("Run in slurm")
        print("\tsleep:")
        print(f"\t    sbatch -J {jname} -p X{partition} -N {nnode} -n {nproc} --nodelist {nodelist} /home/joonho/sandbox/pypbs/slurm_sbatch_sleep.sh")
        if not subwork:
            print("use -sw subwork [amp|vasp|mldyn|nc|vasnc|vaspnc]")

        elif subwork == 'amp':
            if nhl:
                hlstr1 = li2str(nhl, delimit=" ")
                hl2str = li2str(nhl)
                if not jname:
                    jname = 'hl'+hl2str
            if not jname:
                jname = 'amptest'
            print(f"\tsbatch -J {jname} -p X{partition} -N {nnode} -n {nproc} /home/joonho/sandbox/pypbs/slurm_sbatch_vasp.sh")
            print(f"\tsbatch -J {jname} -p X{partition} -N {nnode} -n {nproc} /home/joonho/sandbox/pypbs/slurm_sbatch_py.sh")
            print(slurm.amp)
            print(f"\t1. amp_jobs.sh fp {inf} {partition} {idata} {ndata} | sh")
            print(f"\t1.9 amp_jobs.sh db {inf} 2 60 | sh")
            print(f"\t2. amp_jobs.sh db {inf} 1 | sh")
            print(f"\t3. amp_jobs.sh wrapper2 {inf} 2 | sh")
        
        elif re.search('vas', subwork) or re.search('nc', subwork):
            if re.search('vas', subwork):
                print(f"=== Usage ===\
                        \n\t{os.path.basename(__file__)} {work} -j {jobname} -x 3 -N 4 -np total_proc\
                        \n\tN.B.:: (POSCAR.)name is dirname and jname in qsub") 
                print("=== Prepare VASP directory in platinum")
                print(f"    (1) vas_make_ini.py -s {jobname}")
                print("\tmake POSCAR POTCAR KPOINTS INCAR & directory")
                print(f"    python -m myvasp -j getmag -p {jobname}")
                print(f"    sed -i 's/.*MAGMOM.*/ mag_moment/' INCAR")
                print("\tto modify MAGMON in INCAR from POSCAR in module myvasp.py")
                print(slurm.vas)
            if re.search('nc', subwork):
                print("OORINano/catalysis with SBATCH:")
                if keyvalues:
                    kv  = keyvalues[0]
                else:
                    kv  =   'orr'
                
                #if not jname:
                #    jname=f'{keyvalues}_test'
                print(f"\t:: cat=['orr' (default),'her'], pos=['cp' (default: copy), 'any_other_word']")
                print(f"\tsbatch -J {jname} -p X{partition} -N {nnode} -n {nproc}  slurm_sbatch_nc.sh")
                print(f"\tsbatch -J {jname} -p X{partition} -N {nnode} -n {nproc} --export=cat='{kv}' --export=pos='cp' slurm_sbatch_nc.sh")
                print(f"\t:: if not 'cp', generate")
                print(f"\tsbatch -J {jname} -p X{partition} -N {nnode} -n {nproc} --export=pos='gen' slurm_sbatch_nc.sh")
                print("OORINano/qtnegf with SBATCH:")
                print(f"\t:: Make subdirectory with {jname} - default")
                print(f"\tsbatch -J {jname} -p X{partition} -N {nnode} -n {nproc}  slm_qtnegf.sh")
                print(f"\t:: Run in main directory")
                print(f"\tsbatch -J {jname} -p X{partition} -N {nnode} -n {nproc}  --export=sub=0 slm_qtnegf.sh")
                print("\nOORINano Package Development:")
                print(nc.build)
        elif subwork == 'mldyn':
            print("SBATCH:")
            print(f"\tsbatch -J {jname} -p X2 -N 1 -n 1 --export=hl='{hlstr1}',sf='hl{hl2str}.pt' /home/joonho/sandbox/pypbs/slurm_sbatch_py.sh")
            print("\t    slurm_sbatch_py.sh")
            print("\t\tml_lorenz.py tr -hl $hl -ms $sf")
            print("Direct run:")
            print("    GPU is coded in PyTorch")
            print("\tssh pt|fe; ssh n076 (GPU). fe also has GPU")
            print("    mllorenz.py --> ml_lorenz_gpu.py")
            print("    Loop for nhls")
            print("\tgpu_ml_batch.sh")
            print(f"    mllorenz.py tr -hl {hlstr1} -ms {jname}.pt")
            print(f"    mllorenz.py te -m {jname}.pt -dbp 2")
            print(f"    mllorenz.py -> ml_lorenz_gpu.py|ml_lorenz_cpu.py")
            print("\t-hl hidden layers")
            print("\t-m load saved model of a.pt")
            print("\t-ms save pytorch model such as hl101010")
            print("\t-mi max iteration, default=10^5")
            print("\t-dbp partition [2|3]: data to tr, [val, and] te")
            print(ga.dyn)
        elif subwork == 'crr':
            print("    CRR:DAC =========================")
            print(nc.build)
            print(dac.build)
        print(slurm.pbs)
    elif work == 'hangang':
        print('Hangang Slurm VASP')
        print(submit(jname))
        print('hangang_job.py status | history | show | cancel | hold | release | nodes')
        print('See pypbs/README.hangang.md for the inputs and GPU example.')
    elif work in ('kisti', 'nurion', 'pbs'):
        print("=== Nurion PBS ===")
        print("    Bash ")
        print(kisti.shell)
        print(kisti.pbs)
        print("=== VASP on Nurion ===")
        if subwork == 'vasp':
            print(comment_subj.vasp.run)
            print(comment_sys.server.kisti.pbs)
        print(kisti.vas)
        print("=== NanoCore in KISTI ===")
        print("qsub")
        if keyvalues:
            kv  = keyvalues[0]
        else:
            kv  =   'orr'
        
        if not jname:
            jname=f'{keyvalues}_test'
        print(f"\tqsub -N {jname} $SB/pypbs/obsolete/pbs_vasp_kisti_skl.sh")
        print(f"\tqsub -N {jname} -v cat='{kv}' $SB/pypbs/obsolete/pbs_vasp_kisti_skl.sh")
        print("\nNonoCore Package Development:")
        print(nc.build)

    elif work == 'vasp':
        print("Hangang Slurm: vasp")
        print(kisti.vas)
        print("    Queue: squeue -u \"$USER\"")
        print("Pt(platinum:slurm): vasp")
        print(slurm.vas)
    elif work == 'siesta':
        input_arg = f" {siesta_input}" if inf != "RUN.fdf" else ""
        hangang_script = f'"$SB/scheduler/hangang_siesta.sh"{input_arg}'
        print("Hangang Slurm: siesta")
        print("    (module)")
        for compiler in ("gnu", "intel"):
            print(f'        {compiler:<5} : sbatch -J {siesta_dir} "$SB/scheduler/hangang_siesta_{compiler}.sh"{input_arg}')
        print("    :: INI")
        print(f"        siesta : sbatch -J {siesta_dir} --export=siesta=origin {hangang_script}")
        print(f"        msdft  : sbatch -J {siesta_dir} {hangang_script}")
        print("    (memory)")
        print(f"        sbatch -J {siesta_dir} --ntasks-per-node=128 {hangang_script}")
        print("Platinum Slurm: siesta\n    :: INI")
        print(f'        sbatch -J {siesta_dir} -p X{partition} -N {nnode} -n {nproc} --export=ALL "$SB/scheduler/slurm_siesta.sh" {siesta_input}')
    elif work == 'qtc':
        print("QTC: Alpha Project")
        print(slurm.qtc)
    else:
        print("build more works")
    return 0 
    

def main():

    parser = argparse.ArgumentParser(description="show command Amp/Qchem/ etc ")
    parser.add_argument('work', choices=['slurm','hangang','nurion','kisti','amp','qchem','ga','gpu','vasp','pbs','siesta','qtc'],  help="one of amp, qchem, mldyn for ML dyn")
    parser.add_argument('-mod', choices=('gnu', 'intel'), default='gnu',
                        help='Hangang SIESTA compiler environment (default: gnu)')
    parser.add_argument('-sw', '--subwork', choices=['vasp', 'mldyn', 'nc', 'crr', 'amp', 'vaspnc', 'vasnc'], help="one of amp, qchem, mldyn for ML dyn")
    parser.add_argument('-js','--job_submit', default='qsub', choices=['chi','qsub','getqsub', 'node'],  help="where the job running ")
    parser.add_argument('-j', '--jobname', default='POSCAR.test', help="queue name for qsub shown by qstat")
    parser.add_argument('-vj','--package_job', default='sp', help="vasp job input for vas_make_ini.py; qtc alpha dir")
    parser.add_argument('-sj','--package_subjob', default='mag', help="vasp subjob input for vas_make_ini.py to make INCAR.spmag; qtc input")
    parser.add_argument('-kv', '--keyvalues', nargs='*', help='change a keyword in print')
    parser.add_argument('-no', '--nodename', help='if needed, specify nodename')
    ### flowing slurm option
    parser.add_argument('-inf', '--infile', help='input file in case')
    parser.add_argument('-N', '--nnode', type=int, help='number of nodes; nodes per image for NEB (default: 4)')
    parser.add_argument('-np', '--nproc', type=int, help='number of process: if needed')
    parser.add_argument('-nl', '--nodelist',  help='node list to assign nodes')
    parser.add_argument('-x', '--xpartition', default=3, type=int, choices=[1,2,3,4,5,6], help='if needed, specify nodename')
    parser.add_argument('-o', '--option', default='POSCAR.fin', help='additional input; final POSCAR for NEB')
    parser.add_argument('-ni', '--nimages', default=8, type=int, help='number of intermediate images for NEB only (default: 8)')
    parser.add_argument('-id', '--idata', default=0, type=int, help='start index of data')
    parser.add_argument('-nd', '--ndata', default=100, type=int, help='amount of data')
    mlg = parser.add_argument_group(title = 'machine learning args')
    mlg.add_argument('-dt', '--data_type', default='int', choices=['int','div'], help="data selection type")
    mlg.add_argument('-ft', '--func_type', default='log', choices=['log','pow'], help="gaussian symmetry function parameter type")
    mlg.add_argument('-hl', '--hidden_layers', nargs='*', default=['4','4','4'], help="hidden layers in integer")

    args = parser.parse_args()

    if args.package_job == 'neb' and args.nimages < 1:
        parser.error('-ni/--nimages must be at least 1 for NEB')

    if args.work == 'qtc':
        args.package_subjob = 'switch'
        if args.package_job == 'sp':
            args.package_job = '2.alpha'

    if not args.infile:
        if args.work == 'siesta':
            infile = 'RUN.fdf'
        elif args.subwork == 'amp':
            infile = 'OUTCAR'
        elif args.subwork == 'nc':
            infile = 'test_HER.py'
        else:
            infile = 'OUTCAR'
    else:
        infile = args.infile


    show_command(args.work,args.subwork,args.job_submit,args.jobname,args.package_job,args.package_subjob,infile,args.keyvalues,args.nodename,args.nnode,args.nproc,args.nodelist, args.func_type,args.data_type,args.xpartition,args.option,args.nimages, args.hidden_layers, args.idata, args.ndata, mod=args.mod)

if __name__ == "__main__":
    main()
