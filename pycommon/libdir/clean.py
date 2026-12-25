# ============================================================
# Data structures
# ============================================================
# 
import os
import re
import shlex
import subprocess
from dataclasses import dataclass
from common import *
from .policy import *

@dataclass
class CleanConfig:
    '''
    used for dir_clean
    '''
    selection: str        # 'p', 's', 'm', 'w'
    slist: list
    works: list
    shelljob: str
    exclude: list
    excl_fnames: list
    new_dir: str
    show_match: bool
    all_rm: bool
    yes: bool
    dry_run: bool = False
    siesta_protected: object = None

# ============================================================
# Selection & execution helpers
# ============================================================

def apply_excludes(files, excl_files):
    return [f for f in files if f not in excl_files]


def build_commands(files, config):
    cmds = []
    for f in files:
        source = shlex.quote(f)
        destination = shlex.quote(config.new_dir)
        if config.shelljob == 'rm':
            cmds.append(f"rm {'-r ' if config.all_rm else ''}-- {source}")
        elif config.shelljob in ('mv', 'cp'):
            cmds.append(f"{config.shelljob} -- {source} {destination}")
        elif config.shelljob == 'ln':
            cmds.append(f"rm -- {source} && ln -s -- {shlex.quote('../' + f)} {source}")
    return cmds

def execute_commands(cmds, config, path=None):
    if not cmds:
        return
    ### show commands: job number start from 1
    for i, com in enumerate(cmds):
        print(f"{i+1:>3d} {com}")
    if config.dry_run:
        print(f'[DRY RUN] {len(cmds)} commands; no files changed')
        return
    if config.yes or yes_or_no(f"Execute {len(cmds)} commands?"):
        for cmd in cmds:
            subprocess.run(cmd, shell=True, cwd=path, check=True)

def dir_clean(path, config):
    print(f"[CLEAN] {path}")

    files = list(dict.fromkeys(select_files(path, config)))
    if config.excl_fnames:
        files = apply_excludes(files, config.excl_fnames)
    if config.exclude:
        files = [name for name in files if not any(re.search(pattern, name)
                                                  for pattern in config.exclude)]

    cmds = build_commands(files, config)
    execute_commands(cmds, config, path=path)

    return 0
