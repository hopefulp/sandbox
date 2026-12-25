"""Small SIESTA atom and pseudopotential reference data."""

# PSF first-line XC code -> (functional description, matching FDF settings).
PSF_XC = {
    "ca": ("Ceperley-Alder (LDA)", "XC.functional LDA / XC.authors CA (or PZ)"),
    "wi": ("Wigner (LDA)", "XC.functional LDA / XC.authors Wigner"),
    "hl": ("Hedin-Lundqvist (LDA)", "XC.functional LDA / XC.authors HL"),
    "gl": ("Gunnarson-Lundqvist (LDA)", "XC.functional LDA / XC.authors GL"),
    "bh": ("von Barth-Hedin (LDA)", "XC.functional LDA / XC.authors BH"),
    "pb": ("Perdew-Burke-Ernzerhof (GGA-PBE)", "XC.functional GGA / XC.authors PBE"),
    "rp": ("Revised PBE (GGA-RPBE)", "XC.functional GGA / XC.authors RPBE"),
    "rv": ("revPBE (GGA)", "XC.functional GGA / XC.authors revPBE"),
    "ps": ("PBEsol (GGA)", "XC.functional GGA / XC.authors PBEsol"),
    "pw": ("Perdew-Wang 91 (GGA-PW91)", "XC.functional GGA / XC.authors PW91"),
    "bl": ("Becke-Lee-Yang-Parr (GGA-BLYP)", "XC.functional GGA / XC.authors BLYP"),
    "wc": ("Wu-Cohen (GGA)", "XC.functional GGA / XC.authors WC"),
}

# Explicit (XC.functional, XC.authors) pairs -> compatible PSF header codes.
FDF_XC_CODES = {
    ("lda", "ca"): {"ca"},
    ("lda", "pz"): {"ca"},
    ("lda", "wigner"): {"wi"},
    ("lda", "hl"): {"hl"},
    ("lda", "gl"): {"gl"},
    ("lda", "bh"): {"bh"},
    ("gga", "pbe"): {"pb"},
    ("gga", "rpbe"): {"rp"},
    ("gga", "revpbe"): {"rv"},
    ("gga", "pbesol"): {"ps"},
    ("gga", "pw91"): {"pw"},
    ("gga", "blyp"): {"bl"},
    ("gga", "wc"): {"wc"},
}

# SIESTA output's xc_check label -> PSF code.
OUTPUT_XC_CODES = {
    "ceperley-alder": {"ca"},
    "perdew-zunger": {"ca"},
    "wigner": {"wi"},
    "hedin-lundqvist": {"hl"},
    "gunnarson-lundqvist": {"gl"},
    "von barth-hedin": {"bh"},
    "perdew-burke-ernzerhof": {"pb"},
    "gga perdew, burke & ernzerhof 1996": {"pb"},
    "revised pbe": {"rp"},
    "revpbe": {"rv"},
    "pbesol": {"ps"},
    "perdew-wang 91": {"pw"},
    "becke-lee-yang-parr": {"bl"},
    "wu-cohen": {"wc"},
}


def psf_xc_code(path):
    """Return the second whitespace-separated field of a PSF first line."""
    with open(path, encoding="utf-8", errors="replace") as stream:
        fields = stream.readline().split()
    return fields[1].lower() if len(fields) > 1 else None
