# SPDX-License-Identifier: LGPL-3.0-or-later
# Author: Kristian Lytje

"""
Generate source/core/solvent/SolventTables.cpp, the solvent structure used by the solvent density model, from WAXSiS results.

Usage:
    python generate_solvent_tables.py <output.cpp> <result folder> [<result folder> ...]

Each result folder must hold complete.pdb.gz (a frame of the whole simulation box) and envelope/excludedvolume_0.pdb (a frame of
the pure solvent). Two tables are extracted:
    density:            the solvent density relative to bulk around a heavy atom, by the class of the nearest heavy atom, the number
                        of heavy atoms within 8 Å, and the distance to the nearest one.
    pair_correlation:   h(r) = g(r) - 1 of the oxygens in the bulk solvent.

The atoms are typed by AUSAXS itself through pyausaxs, so the classes match those of SolventDensity.cpp, which must be kept in sync
with atom_classes() below. The typing has changed between versions, so point AUSAXS_LIB to the library of this checkout, e.g.
AUSAXS_LIB=build/lib/libausaxs.so. All solvent molecules must be of the same water model.
"""

import argparse
import gzip
import os
import re
import tempfile
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np
from scipy.optimize import brentq
from scipy.spatial import cKDTree

SOLVENT = {"HOH", "SOL", "WAT", "TIP"}
IONS = {"CIM", "CIP"}
CLASSES = ["C", "CH", "CH2", "CH3", "N", "NH", "NH2", "NH3", "O", "carboxylate O", "OH", "S", "other"]
CLASS_OF_TYPE = {"C": 0, "CH": 1, "CH2": 2, "CH3": 3, "N": 4, "NH": 5, "NH2": 6, "NH3": 7, "O": 8, "OH": 10, "S": 11, "SH": 11}
CARBOXYLATE_DISTANCE = 2.4          # two oxygens closer than this share a carbon or phosphorus
REACH = 8.0                         # the solvent is bulk-like beyond this distance
BIN_WIDTH = 0.1
BINS = round(REACH / BIN_WIDTH)
BURIAL_EDGES = [14, 24, 36]         # heavy atoms within REACH

WATER_DENSITY = 0.0334              # molecules per Å^3
COMPRESSIBILITY_LIMIT = 0.07        # S(0) of water, which fixes the normalisation of the pair distribution
PAIR_BIN_WIDTH = 0.05
PAIR_REACH = 10.0


def read_pdb(path):
    names, residues, xyz = [], [], []
    with (gzip.open(path, "rt") if path.suffix == ".gz" else open(path)) as file:
        for line in file:
            if line.startswith(("ATOM", "HETATM")):
                names.append(line[12:16].strip())
                residues.append(line[17:20].strip())
                xyz.append((float(line[30:38]), float(line[38:46]), float(line[46:54])))
            elif line.startswith("ENDMDL"):
                break
    names, residues, xyz = np.array(names), np.array(residues), np.array(xyz)
    hydrogen = np.array([re.sub(r"[^A-Za-z]", "", n)[:1] == "H" for n in names])
    return names, residues, xyz, hydrogen, np.isin(residues, list(SOLVENT))


def atom_types(names, residues, xyz):
    """Let AUSAXS assign the form factor type of each heavy atom."""
    from pyausaxs import create_molecule, settings
    settings.set("allow_unknown_atoms", "true")
    settings.set("allow_unknown_residues", "true")
    with tempfile.NamedTemporaryFile("w", suffix=".pdb", delete=False) as file:
        for i, (n, r, p) in enumerate(zip(names, residues, xyz)):
            element = r if n == r else re.sub(r"[^A-Za-z]", "", n)[0] # a lone ion shares its name with its residue
            file.write(f"ATOM  {(i+1) % 99999:5d}  {n[:3]:<3s} {r[:3]:>3s} A{1 + i//10 % 9999:4d}    {p[0]:8.3f}{p[1]:8.3f}{p[2]:8.3f}  1.00  0.00          {element:>2s}  \n")
        file.write("END\n")
    try:
        atoms = create_molecule(file.name).atomic_dict()
    finally:
        os.remove(file.name)
    return np.column_stack([atoms["x"], atoms["y"], atoms["z"]]), np.array(atoms["ff_type"])


def atom_classes(types, xyz):
    classes = np.array([CLASS_OF_TYPE.get(t, 12) for t in types])
    oxygens = np.flatnonzero((classes == 8) | (classes == 10))
    if 1 < len(oxygens):
        nearest = cKDTree(xyz[oxygens]).query(xyz[oxygens], k=2)[0][:, 1]
        classes[oxygens[nearest < CARBOXYLATE_DISTANCE]] = 9
    return classes


def solvent_shell(folder):
    """Count the waters and measure the volume around each class of atom in one simulation box."""
    names, residues, xyz, hydrogen, solvent = read_pdb(folder / "complete.pdb.gz")
    ion = np.isin(residues, list(IONS))
    heavy = ~solvent & ~hydrogen & ~ion
    atoms, types = atom_types(names[heavy], residues[heavy], xyz[heavy])
    classes = atom_classes(types, atoms)
    tree = cKDTree(atoms)

    # stay clear of the box faces, where the periodic images are missing
    waters = xyz[solvent & ~hydrogen]
    low = np.percentile(waters, 0.2, axis=0) + 2.5
    high = np.percentile(waters, 99.8, axis=0) - 2.5
    waters = waters[((low < waters) & (waters < high)).all(axis=1)]
    samples = min(12*len(waters), 500000)
    points = np.random.default_rng().uniform(low, high, (samples, 3))
    volume = np.prod(high - low)/samples
    if ion.any():
        ions = cKDTree(xyz[ion])
        waters, points = (p[5 < ions.query(p)[0]] for p in (waters, points))

    counts, bulk = [], []
    for p in (waters, points):
        distance, index = tree.query(p)
        near = distance < REACH
        burial = np.digitize(tree.query_ball_point(p[near], REACH, return_length=True), BURIAL_EDGES)
        table = np.zeros((len(CLASSES), len(BURIAL_EDGES)+1, BINS))
        np.add.at(table, (classes[index[near]], burial, (distance[near]/BIN_WIDTH).astype(int).clip(0, BINS-1)), 1)
        counts.append(table)
        bulk.append((REACH + 0.5 < distance).sum())
    return counts[0], counts[1]*bulk[0]/bulk[1]


def pair_counts(folder):
    """Count the pairs around waters deep enough inside the pure solvent frame that no part of their surroundings is missing."""
    _, _, xyz, hydrogen, solvent = read_pdb(folder / "envelope" / "excludedvolume_0.pdb")
    waters = xyz[solvent & ~hydrogen]
    tree = cKDTree(waters)
    inside = np.ones(len(waters), dtype=bool)
    for direction in np.array([d for d in np.ndindex(3, 3, 3) if d != (1, 1, 1)]) - 1.:
        probe = waters[inside] + (PAIR_REACH + 2.5)*direction/np.linalg.norm(direction)
        inside[inside] = np.isfinite(tree.query(probe, distance_upper_bound=2.6)[0])
    centres = waters[inside][:2500]
    counts = np.zeros(round((PAIR_REACH + 2)/PAIR_BIN_WIDTH))
    for x, neighbours in zip(centres, tree.query_ball_point(centres, PAIR_REACH + 2)):
        counts += np.histogram(np.linalg.norm(waters[neighbours] - x, axis=1), len(counts), (0, PAIR_REACH + 2))[0]
    counts[0] = 0
    return counts, len(centres)


def density_table(shells):
    """Combine the runs, falling back on coarser averages where a class is rarely seen."""
    waters = sum(s[0] for s in shells)
    volume = sum(s[1] for s in shells)
    overall = waters.sum(axis=(0, 1))/np.maximum(volume.sum(axis=(0, 1)), 1e-9)
    by_class = (waters.sum(axis=1) + 30*overall)/(volume.sum(axis=1) + 30)
    return (waters + 20*by_class[:, None])/(volume + 20)


def pair_correlation(pairs):
    counts, centres = sum(p[0] for p in pairs), sum(p[1] for p in pairs)
    r = (np.arange(len(counts)) + 0.5)*PAIR_BIN_WIDTH
    g = counts/centres/(4*np.pi*r**2*PAIR_BIN_WIDTH)
    g /= g[PAIR_REACH < r].mean()
    taper = np.where(r < PAIR_REACH - 2, 1, np.where(r < PAIR_REACH, np.cos(np.pi*(r - PAIR_REACH + 2)/4)**2, 0))

    # the tail is too noisy to give the long-wavelength limit, so it is imposed through the normalisation
    def excess(scale):
        return 1 + 4*np.pi*WATER_DENSITY*np.sum((g*scale - 1)*taper*r**2)*PAIR_BIN_WIDTH - COMPRESSIBILITY_LIMIT
    return ((g*brentq(excess, 0.9, 1.1) - 1)*taper)[r < PAIR_REACH], centres


def write(path, density, pairs, runs, waters, centres):
    def rows(values):
        return ",\n".join("        " + ", ".join(f"{v:.4g}" for v in values[i:i+16]) for i in range(0, len(values), 16))
    blocks = []
    for name, by_burial in zip(CLASSES, density):
        blocks.append(f"    // {name}\n    {{{{\n" + ",\n".join("        {\n" + rows(v) + "\n        }" for v in by_burial) + "\n    }}")
    Path(path).write_text(
        "// SPDX-License-Identifier: LGPL-3.0-or-later\n"
        "// Author: Kristian Lytje\n\n"
        "// Generated by scripts/generate_solvent_tables.py. Do not edit.\n"
        f"// Source: {runs} WAXSiS simulations with {waters} waters near the solutes, and {centres} waters in the bulk.\n\n"
        "#include <solvent/SolventTables.h>\n\n"
        "using namespace ausaxs;\n\n"
        "// indexed by [atom class][burial][distance]\n"
        "const solvent::tables::density_t solvent::tables::density = {{\n" + ",\n".join(blocks) + "\n}};\n\n"
        "const solvent::tables::pair_correlation_t solvent::tables::pair_correlation = {\n" + rows(pairs) + "\n};\n"
    )


def attempt(function, folder):
    try:
        return function(folder)
    except Exception as e:
        print(f"Skipping {folder}: {str(e).strip()[:150]}")
        return None


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("output")
    parser.add_argument("folders", nargs="+", type=Path)
    parser.add_argument("--jobs", type=int, default=4)
    args = parser.parse_args()

    n = len(args.folders)
    with ProcessPoolExecutor(args.jobs) as pool:
        shells = [s for s in pool.map(attempt, [solvent_shell]*n, args.folders) if s is not None]
        pairs = [p for p in pool.map(attempt, [pair_counts]*n, args.folders) if p is not None and 0 < p[1]]
    correlation, centres = pair_correlation(pairs)
    write(args.output, density_table(shells), correlation, len(shells), int(sum(s[0].sum() for s in shells)), centres)


if __name__ == "__main__":
    main()
