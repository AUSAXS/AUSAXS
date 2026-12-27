# SPDX-License-Identifier: LGPL-3.0-or-later
# Author: Kristian Lytje

"""
Generate source/core/solvent/SolventTables.cpp, the solvent structure used by the solvent density model, from WAXSiS results.

Usage:
    python generate_solvent_tables.py <output.cpp> <result folder> [<result folder> ...]

Each result folder must hold complete.pdb.gz (a frame of the whole simulation box) and envelope/excludedvolume_0.pdb (a frame of
the pure solvent). Two sets of tables are extracted:
    atom_features, network: the solvent density relative to bulk at a point, as a function of all heavy atoms around it and the directions
                            of their bonds. It is trained by solvent_density_trainer.cpp, which is compiled on the fly, to give the waters
                            of the simulations the highest likelihood. No scattering intensities are involved.
    pair_correlation:       h(r) = g(r) - 1 of the oxygens in the bulk solvent.
The surface term is not extracted, but kept from the existing file. It must be calibrated again when the density changes much: it is the
difference between the intensities of WAXSiS and those of the model without it, divided by f^2 times the surface area, and averaged over
many proteins as a smooth function of q. The structures must keep their hydrogens for this.

The atoms are typed by AUSAXS itself through pyausaxs, so the classes match those of SolventDensity.cpp, which must be kept in sync
with atom_classes() below. The typing has changed between versions, so point AUSAXS_LIB to the library of this checkout, e.g.
AUSAXS_LIB=build/lib/libausaxs.so. All solvent molecules must be of the same water model.
"""

import argparse
import gzip
import os
import re
import subprocess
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
BOND_LENGTH = 1.95                  # heavy atoms closer than this are bound to each other
CONTACT = 2.3                       # no water comes closer to a heavy atom than this
BULK = 9.0                          # the solvent is bulk-like beyond this distance
KNOTS, CHANNELS, FEATURES, HIDDEN = 36, 7, 4, 12
POINT_DENSITY = 0.12                # of the points at which the volume is sampled, per Å^3
MAX_WATERS = 3500                   # taken from each run, so that large solutes do not dominate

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


def orientations(atoms):
    """The direction away from the bonds of each atom, and the normal of the plane they lie in; see find_orientations in SolventDensity.cpp."""
    def unit(v):
        length = np.linalg.norm(v)
        return v/length if 0.15 < length else np.zeros(3)
    bonds = [[j for j in near if j != i] for i, near in enumerate(cKDTree(atoms).query_ball_point(atoms, BOND_LENGTH))]
    axes, normals = np.zeros_like(atoms), np.zeros_like(atoms)
    for i, bound in enumerate(bonds):
        if not bound:
            continue
        axes[i] = unit(atoms[i] - atoms[bound].mean(axis=0))
        if len(bound) == 1:
            neighbour = bound[0]
            plane = [atoms[i] - atoms[neighbour]] + [atoms[j] - atoms[neighbour] for j in bonds[neighbour] if j != i]
        else:
            plane = [atoms[j] - atoms[i] for j in bound]
        if len(plane) < 2:
            continue
        normal = unit(np.cross(plane[0], plane[1]))
        if all(abs(normal @ b) <= 0.3*np.linalg.norm(b) for b in plane[2:]):
            normals[i] = normal
    return axes, normals


def solvent_shell(folder):
    """The atoms of one simulation box, the waters around them, and random points measuring the volume available to the waters."""
    names, residues, xyz, hydrogen, solvent = read_pdb(folder / "complete.pdb.gz")
    ion = np.isin(residues, list(IONS))
    heavy = ~solvent & ~hydrogen & ~ion
    atoms, types = atom_types(names[heavy], residues[heavy], xyz[heavy])
    tree = cKDTree(atoms)

    # stay clear of the box faces, where the periodic images are missing
    waters = xyz[solvent & ~hydrogen]
    low = np.percentile(waters, 0.2, axis=0) + 2.5
    high = np.percentile(waters, 99.8, axis=0) - 2.5
    waters = waters[((low < waters) & (waters < high)).all(axis=1)]
    rng = np.random.default_rng()
    points = rng.uniform(low, high, (int(np.prod(high - low)*POINT_DENSITY), 3))
    if ion.any():
        ions = cKDTree(xyz[ion])
        waters, points = (p[5 < ions.query(p)[0]] for p in (waters, points))

    water_distance, point_distance = tree.query(waters)[0], tree.query(points)[0]
    waters_per_point = (BULK + 0.5 < water_distance).sum()/(BULK + 0.5 < point_distance).sum()
    waters = waters[(CONTACT < water_distance) & (water_distance < BULK)]
    points = points[(CONTACT < point_distance) & (point_distance < BULK)]
    kept = min(1, MAX_WATERS/len(waters))
    waters, points = (p[rng.random(len(p)) < kept] for p in (waters, points))
    return atoms, atom_classes(types, atoms), *orientations(atoms), waters, points, waters_per_point


def train(shells, epochs):
    """Fit the density with the trainer, and return its parameters as (atom features, network layers)."""
    with tempfile.TemporaryDirectory() as folder:
        folder = Path(folder)
        for i, (atoms, classes, axes, normals, waters, points, waters_per_point) in enumerate(shells):
            with open(folder / f"{i}.bin", "wb") as file:
                np.array([1, len(atoms), len(waters), len(points)], "i4").tofile(file)
                np.array([waters_per_point], "f4").tofile(file)
                for array, kind in ((atoms, "f4"), (classes, "i4"), (axes, "f4"), (normals, "f4"), (waters, "f4"), (points, "f4")):
                    array.astype(kind).tofile(file)
        source = Path(__file__).with_name("solvent_density_trainer.cpp")
        subprocess.run(["g++", "-O3", "-march=native", "-ffast-math", "-fopenmp", "-std=c++20", source, "-o", folder / "trainer"], check=True)
        # every tenth run is held out to monitor the training
        files = [f"{0 if i % 10 == 0 else 1}:{folder / f'{i}.bin'}" for i in range(len(shells))]
        subprocess.run([folder / "trainer", folder / "network", "0", str(FEATURES), str(HIDDEN), str(epochs), "1e-5", *files], check=True)
        values = np.fromfile(folder / "network", "f4", offset=8)

    def take(*shape):
        nonlocal values
        size = int(np.prod(shape))
        part, values = values[:size].reshape(shape), values[size:]
        return part
    features = take(FEATURES, len(CLASSES), KNOTS, CHANNELS).transpose(1, 2, 3, 0).copy()
    features[:, -1] = 0 # the contributions vanish at the last knot
    network = {
        "input_weights": take(HIDDEN, FEATURES), "input_bias": take(HIDDEN), "hidden_weights": take(HIDDEN, HIDDEN), "hidden_bias": take(HIDDEN),
        "output": take(HIDDEN)
    }
    take(1) # a constant, which cancels
    network["direct"] = take(FEATURES)
    return features, network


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


def write(path, features, network, surface_term, pairs, runs, waters, centres):
    def row(values):
        return ", ".join(f"{v:.4g}" if 1e-5 < abs(v) else "0" for v in values)

    def rows(values):
        return ",\n".join("        " + ", ".join(f"{v:.4g}" for v in values[i:i+16]) for i in range(0, len(values), 16))

    blocks = []
    for name, by_knot in zip(CLASSES, features):
        knots = ",\n".join("        {{" + ", ".join("{" + row(channel) + "}" for channel in knot) + "}}" for knot in by_knot)
        blocks.append(f"    // {name}\n    {{{{\n{knots}\n    }}}}")
    layers = []
    for name, values in network.items():
        if values.ndim == 1:
            layers.append(f"    .{name} = {{{row(values)}}}")
        else:
            matrix = ",\n".join(f"        std::array<float, {values.shape[1]}>{{{row(v)}}}" for v in values)
            layers.append(f"    .{name} = {{\n{matrix}\n    }}")
    Path(path).write_text(
        "// SPDX-License-Identifier: LGPL-3.0-or-later\n"
        "// Author: Kristian Lytje\n\n"
        "// Generated by scripts/generate_solvent_tables.py. Do not edit.\n"
        f"// Source: {runs} WAXSiS simulations with {waters} waters near the solutes, and {centres} waters in the bulk.\n\n"
        "#include <solvent/SolventTables.h>\n\n"
        "using namespace ausaxs;\n\n"
        "// indexed by [atom class][knot][channel][feature]\n"
        "const solvent::tables::atom_features_t solvent::tables::atom_features = {{\n" + ",\n".join(blocks) + "\n}};\n\n"
        "const solvent::tables::Network solvent::tables::network = {\n" + ",\n".join(layers) + "\n};\n\n"
        f"const solvent::tables::surface_term_t solvent::tables::surface_term = {{{surface_term}}};\n\n"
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
    parser.add_argument("--epochs", type=int, default=8)
    args = parser.parse_args()

    current = Path(__file__).resolve().parents[1] / "source/core/solvent/SolventTables.cpp"
    surface_term = re.search(r"surface_term = \{([^}]*)\}", current.read_text())[1]

    n = len(args.folders)
    with ProcessPoolExecutor(args.jobs) as pool:
        shells = [s for s in pool.map(attempt, [solvent_shell]*n, args.folders) if s is not None]
        pairs = [p for p in pool.map(attempt, [pair_counts]*n, args.folders) if p is not None and 0 < p[1]]
    correlation, centres = pair_correlation(pairs)
    waters = sum(len(s[4]) for s in shells)
    write(args.output, *train(shells, args.epochs), surface_term, correlation, len(shells), waters, centres)


if __name__ == "__main__":
    main()
