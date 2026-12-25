#!/home/joonho/anaconda3/bin/python
"""Summarize SIESTA inputs without reading calculation output or PSF files."""

import argparse
import re
import sys

import numpy as np
import spglib
from tabulate import tabulate

from libfdf import FDFError, input_path, normalize_key, read_fdf
from libmath import number
from libsiesta import DEFAULT_VACUUM_THRESHOLD, analyze_vacuum, classify_md_run, read_atoms


def enabled(value):
    return value is not None and value.lower().strip(".") in ("", "true", "t", "yes", "1")


def vacuum_rows(analysis, threshold, grid):
    labels = ("Molecule / Cluster", "Wire / Tube", "Slab / Layer", "Bulk")
    yield "최대 간격 (a, b, c)", " / ".join(f"{g:.3f}" for g in analysis.gaps) + " Å"
    yield f"진공 방향 (≥ {threshold:g} Å)", ", ".join(analysis.vacuum_axes) or "없음"
    dim = analysis.dimension
    yield "간격 기준", f"{dim}D ({labels[dim]})"
    yield "결합 차원", f"{analysis.bond_dimension}D"
    if dim != analysis.bond_dimension:
        yield "차원 확인", "간격과 결합 판정이 다름"
    if grid and len(grid) == 3:
        matrix = np.array([[number(x) for x in row.split()[:3]] for row in grid])
        if np.array_equal(matrix, np.diag(np.diag(matrix))):
            sampled = [axis for axis, n in zip("abc", matrix.diagonal())
                       if abs(n) > 1 and axis in analysis.vacuum_axes]
            if sampled:
                yield "k-grid 확인", "진공 방향에 여러 k점 (" + ", ".join(sampled) + ")"


def crystal_system(space_group):
    for upper, name in ((2, "Triclinic"), (15, "Monoclinic"), (74, "Orthorhombic"),
                        (142, "Tetragonal"), (167, "Trigonal"), (194, "Hexagonal"),
                        (230, "Cubic")):
        if space_group <= upper:
            return name


def structure_rows(get, mode, threshold):
    atoms = read_atoms(get)
    count = get("NumberOfAtoms") or (str(len(atoms)) if atoms else None)
    grid = get("kgrid_Monkhorst_Pack")
    analysis = analyze_vacuum(atoms, threshold)
    if mode != "auto":
        periodic = mode == "crystal"
    elif analysis is not None:
        # Keep networks with real periodic bonds even if the gap cutoff is low.
        periodic = max(analysis.dimension, analysis.bond_dimension) > 0
    else:
        periodic = (get("LatticeVectors") or get("LatticeParameters") or get("KgridCutoff")
                    or get("BandLines") or (grid and mesh(grid) != "1 × 1 × 1"))
    formula = atoms.get_chemical_formula() if atoms else None
    if count and formula:
        count = f"{count} ({formula})"
    if periodic and analysis:
        bulk = analysis.dimension == 3 and analysis.bond_dimension == 3
        # For a wire or slab, classify only the simulation lattice.
        positions, numbers = (atoms.get_scaled_positions(), atoms.numbers) if bulk else ([[0, 0, 0]], [1])
        sym = spglib.get_symmetry_dataset((atoms.cell.array, positions, numbers), symprec=1e-3)
        description = "판정 불가"
        if sym is not None:
            info = sym if isinstance(sym, dict) else vars(sym)
            description = crystal_system(info["number"])
            if bulk:
                primitive = len(set(info["mapping_to_primitive"]))
                name = info["international"]
                if info["number"] == 227 and primitive == 2 and len(set(atoms.numbers)) == 1:
                    name = f"Diamond ({name})"
                description += f", {name}"
                if primitive == len(atoms):
                    description += ", primitive cell"
        yield "결정구조" if bulk else "계산 셀의 격자형", description
    elif not periodic:
        shape = "분자 / 클러스터"
        if atoms and len(atoms) == 3 and formula == "H2O":
            h1, h2 = np.where(atoms.numbers == 1)[0]
            oxygen = list(atoms.numbers).index(8)
            angle = atoms.get_angle(h1, oxygen, h2, mic=atoms.pbc.any())
            shape = ("선형" if angle > 179.9 else "굽은형") + f" (H–O–H {angle:.2f}°)"
        elif get("Zmatrix"):
            shape = "Z-matrix"
        yield "분자구조", shape
    yield "원자 수", count
    if analysis:
        yield "셀 길이 (a, b, c)", " / ".join(f"{n:.4f}" for n in atoms.cell.lengths()) + " Å"
        yield "셀 각도 (α, β, γ)", " / ".join(f"{n:.2f}°" for n in atoms.cell.angles())
        yield from vacuum_rows(analysis, threshold, grid)
    elif atoms is None:
        yield "진공 분석", "셀 또는 원자 좌표 확인 필요"
    else:
        yield "진공 분석", "입력에 셀 미지정"


def run_rows(get):
    method = get("MD.TypeOfRun")
    steps = get("MD.Steps") or get("MD.NumCGsteps")
    if not method:
        method = "CG" if steps and steps != "0" else "Single point (기본)"
    key = normalize_key(method)
    if classify_md_run(method, steps)[0] == "sp":
        yield "계산 종류", "Single point (CG, 0 steps)"
    elif key in ("cg", "broyden", "fire"):
        cell = "variable" if enabled(get("MD.VariableCell")) else "fixed"
        yield "계산 종류", f"Optimization ({method}, cell = {cell})"
        yield "최대 step", steps
        yield "힘 수렴 기준", get("MD.MaxForceTol")
    elif key in ("fc", "forceconstants"):
        yield "계산 종류", f"Force constants ({method})"
        yield "원자 변위", get("FC.Displacement") or get("MD.FCDispl")
        if get("FC.First") and get("FC.Last"):
            yield "변위 원자", get("FC.First") + "–" + get("FC.Last")
    elif key in ("verlet", "nose", "parrinellorahman", "noseparrinellorahman", "anneal"):
        yield "계산 종류", f"MD ({method})"
        yield "초기 온도", get("MD.InitialTemperature")
        yield "시간 간격", get("MD.LengthTimeStep")
        yield "MD steps", steps
        yield "마지막 step", get("MD.FinalTimeStep")
    else:
        yield "계산 종류", method


def mesh(rows):
    if len(rows) == 3:
        matrix = [row.split() for row in rows]
        if any(number(row[j]) for i, row in enumerate(matrix) for j in range(3) if i != j):
            return " / ".join(rows)
        dims = [row[i] for i, row in enumerate(matrix)]
        shift = [row[3] if len(row) > 3 else "0" for row in matrix]
        suffix = " (shift " + ", ".join(shift) + ")" if any(map(number, shift)) else ""
        return " × ".join(dims) + suffix
    return " × ".join(" ".join(rows).split())


def optical_rows(get):
    yield "광학 계산", get("Optical.PolarizationType") or "On"
    if get("Optical.Mesh"):
        yield "Optical mesh", mesh(get("Optical.Mesh"))
    if get("Optical.Vector"):
        vector = [number(x) for x in " ".join(get("Optical.Vector")).split()]
        sep = "" if all(x in (0, 1) for x in vector) else " "
        yield "편광 방향", "[" + sep.join(f"{x:g}" for x in vector) + "]"
    low, high = get("Optical.EnergyMinimum"), get("Optical.EnergyMaximum")
    if low and high:
        start, end = low.split(), high.split()
        if len(start) == len(end) == 2 and start[1] == end[1]:
            yield "광자 에너지 범위", f"{number(start[0]):g}–{number(end[0]):g} {end[1]}"
        else:
            yield "광자 에너지 범위", f"{low} – {high}"
    else:
        yield "광자 에너지 하한", low
        yield "광자 에너지 상한", high
    yield "Optical broadening", get("Optical.Broaden")


def summary(document, mode, threshold=DEFAULT_VACUUM_THRESHOLD):
    values = document.as_dict()

    def get(key, default=None):
        return values.get(normalize_key(key), default)

    yield "SystemName", get("SystemName") or get("SystemLabel")
    yield from structure_rows(get, mode, threshold)
    yield from run_rows(get)
    xc = [get("XC.functional"), get("XC.authors")]
    yield "XC", " / ".join(filter(None, xc))
    yield "Basis", get("PAO.BasisSize") or ("PAO.Basis block" if get("PAO.Basis") else None)
    yield "Energy shift", get("PAO.EnergyShift")
    yield "Mesh cutoff", get("MeshCutoff")
    if get("kgrid_Monkhorst_Pack"):
        yield "SCF k-grid", mesh(get("kgrid_Monkhorst_Pack"))
    yield "k-grid cutoff", get("KgridCutoff")
    if get("BandLines"):
        labels = [row.split()[4] if len(row.split()) > 4 else "(" + " ".join(row.split()[1:4]) + ")"
                  for row in get("BandLines")]
        yield "밴드 경로", " → ".join("Γ" if x.lstrip("\\").lower() == "gamma" else x for x in labels)
    if enabled(get("OpticalCalculation")):
        yield from optical_rows(get)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("paths", nargs="*", default=["."], help="FDF files or job directories")
    parser.add_argument("--structure", choices=("auto", "molecule", "crystal"), default="auto",
                        help="override the structure label, keeping the measured gaps")
    parser.add_argument("--vacuum-threshold", "--vacuum", type=float, metavar="ANG",
                        default=DEFAULT_VACUUM_THRESHOLD,
                        help="minimum nuclear gap in angstroms for vacuum (default: %(default)s)")
    parser.add_argument("--markdown", action="store_true", help="print Markdown tables")
    args = parser.parse_args()
    if not np.isfinite(args.vacuum_threshold) or args.vacuum_threshold <= 0:
        parser.error("--vacuum-threshold must be finite and positive")
    status = 0
    for path in args.paths:
        try:
            source = input_path(path)
            if source.suffix.lower() in (".out", ".log"):
                raise FDFError("specify an FDF input file or job directory")
            document = read_fdf(source)
            if not document.entries:
                raise FDFError("empty input")
            rows = [(k, re.sub(r"\bAng\b", "Å", v))
                    for k, v in summary(document, args.structure, args.vacuum_threshold) if v]
            print(f"{source}\n")
            print(tabulate(rows, headers=["항목", "설정"], tablefmt="pipe" if args.markdown else "simple",
                           disable_numparse=True))
            print()
        except (OSError, ValueError, KeyError, IndexError) as exc:
            print(f"{path}: {exc}", file=sys.stderr)
            status = 1
    return status


if __name__ == "__main__":
    sys.exit(main())
