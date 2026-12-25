#!/home/joonho/anaconda3/bin/python

import argparse
import re
import os
import sys
import shlex
from common import get_files_patterns, yes_or_no

def make_newfname(fname, pattern, dic_writing):
    ### ap for append; rp for replace
    style = dic_writing['style']
    if dic_writing['word']:
        ch_word = dic_writing['word']

    if  style == 'ap':
        ### rename root or just append suffix
        if dic_writing['opt'] == 'root' and re.search('\.',fname):
            fn = re.split('\.',fname)
            new_fname = fn[0] + dic_writing['word'] + '.' + fn[1]
        else:
            new_fname = fname + dic_writing['word']
    elif style == 'rp':
        if not 'ch_word' in locals():
            ch_word = ""
        new_fname = fname.replace(pattern, ch_word)
    return new_fname


def ch_fname_recursive(dir1, job, m_tag, pattern, Linverse, dic_writing, L_dir, exceptions,ex_opt, dir_out, Lparents,Lrecur, run, only_dir=False):
    print(f"{dir1}")
    if not dir1:
        pwd = os.getcwd()
        dir1 = pwd
    print(f"####.... enter {dir1} directory")
    os.chdir(dir1)
    ch_fname(job, m_tag, pattern, Linverse, dic_writing, L_dir, exceptions,ex_opt, dir_out, Lparents,Lrecur, run, only_dir)

    p_files = os.listdir('.')
    for f in p_files:
        ### without check not link-directory, this makes error
        if os.path.isdir(f) and not os.path.islink(f):
            ch_fname_recursive(f, job, m_tag, pattern, Linverse, dic_writing, L_dir, exceptions,ex_opt, dir_out, Lparents,Lrecur, run, only_dir)
    os.chdir('..')
    print(f"####....... exit {dir1} directory")
    return 0


def ch_fname(job, m_tag, pattern, Linverse, dic_writing, L_dir, exceptions, ex_opt, dir_out, Lparents,Lrecur, Lrun, only_dir=False):
    pwd = os.getcwd()

    if only_dir:
        with os.scandir(pwd) as entries:
            dirs = [entry.name for entry in entries if entry.is_dir(follow_symlinks=False)]
        matches = {
            'p': re.match,
            's': lambda patt, name: name.endswith(patt),
            'm': re.search,
            'f': lambda patt, name: name == patt.rstrip('/'),
        }[m_tag]
        l_file = sorted(name for name in dirs
                        if any(matches(patt, name) for patt in pattern) != Linverse)
    elif m_tag == 'f':
        l_file = pattern
    else:
        l_file = get_files_patterns(m_tag, pattern, pwd, Ldir=L_dir,
                                    Linverse=Linverse, Lparents=Lparents)
    if exceptions:
        ### using whole word or matching word
        if ex_opt == 'm':
            for fex in exceptions:
                ### exclude by matching
                for i in range(len(l_file)-1,-1,-1):
                    if re.match(fex, l_file[i]):
                        l_file.remove(l_file[i])
        ### exception with matching, for whole matching: l_file.remove(fex) 
        else:
            for fex in exceptions:
                l_file = [ x for x in l_file if fex not in x ]
    if job == "ls":
        for name in l_file:
            print(name)
        return 0
    if not l_file:
        print("No matching directories" if only_dir else "No matches")
        return 0

    commands = []
    renames = []
    ### mv is move to dir
    if job == "mv" :
        ### secure dir_out directory exists not to delete files
        if not os.path.isdir(dir_out):
            comm = shlex.join(["mkdir", "--", dir_out])
            os.system(comm)
        for f in l_file:
            comm = shlex.join([job, '--', f, dir_out])
            #print(comm)
            if not os.path.exists(f'{dir_out}/{f}'):
                commands.append(comm)
            else:
                print(f"there exists target file {dir_out}/{f}")

    elif job in ('rename', 'cp'):
        targets = set()
        for fname in l_file:
            if only_dir and not Linverse and m_tag == 'p' and dic_writing['style'] == 'rp':
                # Replace just the leading match, even if the prefix occurs again.
                match = next(m for patt in pattern if (m := re.match(patt, fname)))
                new_name = (dic_writing['word'] or '') + fname[match.end():]
            else:
                new_name = make_newfname(fname, pattern[0], dic_writing)
            if not new_name or os.path.lexists(new_name) or new_name in targets:
                sys.exit(f"Invalid or occupied target {new_name!r}. Stop!")
            targets.add(new_name)
            if job == 'rename':
                renames.append((fname, new_name))
            else:
                commands.append(shlex.join(['cp', '--', fname, new_name]))
    else:
        ### rewrite mode
        for f in l_file:
            if job == 'rm':
                com = shlex.join([job, '--', f])
            elif job == 'cp':
                for d in dir_out:
                    com = 'cp %s %s' % (f, d)
            elif job == 'chmod':
                com = f'{job} {mode} {f}'
            #elif job == 'mv':
            #    com = f'mv {f} {dir_out}
            commands.append(com)

                
    
    for src, dst in renames:
        print(shlex.join(['mv', '--', src, dst]))
    for com in commands:
        print(com)
    if Lrun or yes_or_no("will you run? "):
        for src, dst in renames:
            if os.path.lexists(dst):
                sys.exit(f"Target {dst!r} already exists. Stop!")
            os.rename(src, dst)
        for com in commands:
            os.system(com)
    return 0              


def main():
    parser = argparse.ArgumentParser(description='Command Line Interface to deal with directory')
    parser.add_argument( 'job', choices=['ls', 'mv', 'rm', 'rename', 'cp', 'chmod'],  help='shell command: ?mvdir')
    gmatch = parser.add_mutually_exclusive_group()
    gmatch.add_argument( '-p', '--prefix', nargs='*', help='prefix of filename')
    gmatch.add_argument( '-s', '--suffix', nargs='*', help='list several suffixes')
    gmatch.add_argument( '-m', '--match', nargs='*', help='find matching string')
    gmatch.add_argument( '-mt', '--match_type', default='m', choices=['p', 'm', 's'], help='find matching string in prefix, middle, suffix')
    parser.add_argument( '-ms', '--match_string', nargs='*', help='input matching string')
    parser.add_argument( '-i', '--infiles', nargs='*', help='input file list')
    parser.add_argument( '-v', '--inverse', action='store_true', help='after find matching, inverse the selection')
    grewrite = parser.add_argument_group(title='file name rewriting method')
    grewrite.add_argument('-rs', '--rewrite_style', default='rp', choices=['ap', 'rp', 'mo'], help='fname changing style: append, replace, mode')
    grewrite.add_argument( '-rw', '--rewrite_word', help='string for replacement, if not empty')
    grewrite.add_argument( '-ro', '--rewrite_option', help='which word to be replaced: use period or not')
    #change.add_argument('-a', '--append', help="add suffix by -a to the original filename without extension")
    #change.add_argument('-mo', '--mode', default='755', choices=['755','644'], help="input chmod")
    scope = parser.add_mutually_exclusive_group()
    scope.add_argument('-id', '--include_dir', action='store_true', help='select files and directories')
    scope.add_argument('-od', '--only_dir', '--only-dir', action='store_true',
                       help='select directories only, excluding symlinks (e.g. ls -p R --only_dir)')
    parser.add_argument( '-ip', '--include_parents', action='store_true', help='include dirname to filename')
    parser.add_argument( '-e', '--excluded', nargs='*', help='filename to be excluded')
    parser.add_argument( '-eo', '--excluded_opt', help='default==m, excluded fname option: matching or fullname')
    parser.add_argument( '-d', '-nd', '--directory', type=str, default='tmppy', help='target directory to move files')
    parser.add_argument( '-re', '--recursive', action='store_true', help='try subdirectories')
    parser.add_argument( '-r', '--run', action='store_true', help='run or not-False')
    args = parser.parse_args()

    ### select matching style
    if args.prefix:
        matching=args.prefix
        m_tag = 'p'
    elif args.suffix:
        matching=args.suffix
        m_tag = 's'
    elif args.match:
        matching=args.match
        m_tag = 'm'
    ### specify filename
    elif args.match_string:
        matching = args.match_string
        m_tag = args.match_type
    elif args.infiles and args.only_dir:
        matching=args.infiles
        m_tag = 'f'
    elif args.only_dir and args.job == 'ls':
        matching = ['']
        m_tag = 'p'
    else:
        parser.error("give a pattern with -p, -s, -m or -ms")
    if args.job == 'rename' and args.rewrite_style == 'ap' and not args.rewrite_word:
        parser.error("append requires -rw WORD")

    dic_rewrite = {'style': args.rewrite_style, 'word':args.rewrite_word, 'opt': args.rewrite_option}

    pwd = os.getcwd()
    if args.recursive:
        ch_fname_recursive(pwd, args.job, m_tag, matching, args.inverse, dic_rewrite, args.include_dir, args.excluded, args.excluded_opt, args.directory,args.include_parents,args.recursive, args.run, args.only_dir)
    else:
        ch_fname(args.job, m_tag, matching, args.inverse, dic_rewrite, args.include_dir, args.excluded, args.excluded_opt, args.directory,args.include_parents,args.recursive, args.run, args.only_dir)

if __name__ == "__main__":
    main()
