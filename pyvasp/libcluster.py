# libcluster.py
import os
import re
import socket

def detect_cluster():
    override = os.environ.get("VASP_CLUSTER", "").strip().lower()
    if override:
        if override == "nurion":
            return "kisti"
        if override not in {"pt", "kisti", "hangang"}:
            raise ValueError("VASP_CLUSTER must be pt, nurion (kisti), or hangang")
        return override
    hostname = socket.gethostname().lower()

    if re.match(r"login0[1-4](?:\.|$)", hostname):
        return "kisti"
    elif hostname.startswith("tgm-master"):
        return "pt"
    else:
        return "unknown"
