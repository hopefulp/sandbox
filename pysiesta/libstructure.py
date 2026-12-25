"""Classify ASE Atoms by periodicity, orientation, composition and symmetry."""
from typing import Dict, NamedTuple, Optional, Tuple

from periodic_table import PERIODIC_TABLE
from libmath import periodic_gaps, translation_rank


SYSTEM_TYPES = ("mol", "metal-wire", "nonmetal-wire", "metal-slab", "nonmetal-slab", "crystal")
DEFAULT_VACUUM_THRESHOLD = 4.0  # angstroms


class VacuumAnalysis(NamedTuple):
    gaps: Tuple[float, float, float]
    vacuum_axes: Tuple[str, ...]
    bond_dimension: int

    @property
    def dimension(self):
        """Estimate dimensionality from gaps along the three plane normals."""
        return 3 - len(self.vacuum_axes)

    @property
    def periodic_axes(self):
        """Lattice directions that do not contain a vacuum gap."""
        return tuple(axis for axis in "abc" if axis not in self.vacuum_axes)


def _is_metal(symbol):
    return symbol in PERIODIC_TABLE and PERIODIC_TABLE[symbol][1] == "metal"


def _bond_dimension(atoms, *, omit_metal_bonds=False):
    """Maximum rank of periodic translations within a connected bond network."""
    from ase.neighborlist import natural_cutoffs, neighbor_list

    graph = [[] for _ in atoms]
    i, j, shifts = neighbor_list("ijS", atoms, natural_cutoffs(atoms, mult=1.2))
    if omit_metal_bonds:
        import numpy as np

        metal = np.array([_is_metal(symbol) for symbol in atoms.get_chemical_symbols()])
        keep = ~(metal[i] & metal[j])
        i, j, shifts = i[keep], j[keep], shifts[keep]
    for src, dst, shift in zip(i, j, shifts):
        graph[src].append((dst, shift))

    return translation_rank(graph)


def analyze_vacuum(atoms, threshold=DEFAULT_VACUUM_THRESHOLD):
    """Largest nucleus-free gaps in Å, normal to the bc, ca and ab planes.

    The gap includes the wrap from the last nucleus to the first in the next
    cell. No atomic radii are subtracted. Return None for an unspecified cell.
    ASE and NumPy are loaded only for geometry analysis.
    """
    import numpy as np

    if not np.isfinite(threshold) or threshold <= 0:
        raise ValueError("vacuum threshold must be finite and positive")
    if atoms is None or not len(atoms) or not atoms.cell.any():
        return None
    if any(flag and not present for flag, present in zip(atoms.pbc, atoms.cell.any(axis=1))):
        raise ValueError("a periodic direction has no lattice vector")
    cell = atoms.cell.complete()
    if np.linalg.matrix_rank(cell.array) != 3:
        raise ValueError("lattice vectors must be linearly independent")
    gaps = periodic_gaps(atoms.get_scaled_positions(wrap=False), cell.reciprocal())
    gaps[~atoms.cell.any(axis=1)] = np.inf
    axes = tuple(axis for axis, gap, pbc in zip("abc", gaps, atoms.pbc)
                 if not pbc or gap >= threshold)
    return VacuumAnalysis(tuple(map(float, gaps)), axes, _bond_dimension(atoms))


def crystal_system(space_group):
    for upper, name in ((2, "Triclinic"), (15, "Monoclinic"), (74, "Orthorhombic"),
                        (142, "Tetragonal"), (167, "Trigonal"), (194, "Hexagonal"),
                        (230, "Cubic")):
        if space_group <= upper:
            return name


def cartesian_orientation(cell, axes):
    """Cartesian axis or plane if aligned, otherwise use the lattice axes."""
    import numpy as np

    if len(axes) not in (1, 2):
        return None
    vectors = [cell["abc".index(axis)] for axis in axes]
    normal = vectors[0] if len(axes) == 1 else np.cross(*vectors)
    direction = np.abs(normal) / np.linalg.norm(normal)
    i = int(direction.argmax())
    if direction[i] > 1 - 1e-6:
        return "xyz"[i] if len(axes) == 1 else ("yz", "xz", "xy")[i]
    return None


class SystemCharacteristics(NamedTuple):
    kind: str
    dimension: int
    periodic_axes: Tuple[str, ...]
    cartesian: Optional[str]
    elements: Tuple[str, ...]
    vacuum: Optional[VacuumAnalysis]
    symmetry: object  # spglib dataset for bulk, when available
    element_dimensions: Dict[str, int]

    @property
    def periodic_elements(self):
        if self.dimension == 0:
            return ()
        return tuple(sorted(symbol for symbol, rank in self.element_dimensions.items()
                            if rank == self.dimension))

    @property
    def name(self):
        return self.kind

    @property
    def crystal_system(self):
        if self.symmetry is not None:
            number = (self.symmetry["number"] if isinstance(self.symmetry, dict)
                      else self.symmetry.number)
            return crystal_system(number)
        return None

    @property
    def is_metal_slab(self):
        return self.kind == "metal-slab"


def analyze_system(atoms, threshold=DEFAULT_VACUUM_THRESHOLD):
    """Classify geometry for input presets, retaining elemental ranks separately.

    A metal wire/slab needs a spanning metal network. In mixed structures,
    remove metal-metal bonds: a finite adsorbate cannot span the structure,
    whereas an extended carbide/nitride sheet can through its mixed bonds.
    """
    if atoms is None or not len(atoms):
        raise ValueError("system classification requires atoms")
    elements = tuple(dict.fromkeys(atoms.get_chemical_symbols()))
    vacuum = analyze_vacuum(atoms, threshold)
    axes = vacuum.periodic_axes if vacuum else ()
    dimension = len(axes)
    symmetry = None
    kind = ("mol", "wire", "slab", "crystal")[dimension]
    ranks = dict.fromkeys(elements, 0)
    if vacuum and vacuum.bond_dimension:
        if len(elements) == 1:
            ranks[elements[0]] = vacuum.bond_dimension
        else:
            for symbol in elements:
                ranks[symbol] = _bond_dimension(atoms[atoms.symbols == symbol])
    if dimension in (1, 2):
        metal = any(rank == dimension and _is_metal(symbol) for symbol, rank in ranks.items())
        if metal and any(not _is_metal(symbol) for symbol in elements):
            metal = _bond_dimension(atoms, omit_metal_bonds=True) < dimension
        kind = ("metal-" if metal else "nonmetal-") + kind
    if dimension == 3:
        import spglib

        symmetry = spglib.get_symmetry_dataset(
            (atoms.cell.array, atoms.get_scaled_positions(), atoms.numbers), symprec=1e-3)
    return SystemCharacteristics(kind, dimension, axes, cartesian_orientation(atoms.cell, axes),
                                 elements, vacuum, symmetry, ranks)
