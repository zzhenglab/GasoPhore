"""Measure the surface chemistry seen by finite spherical probes in a periodic crystal."""
from collections import Counter
from itertools import product
import json
from pathlib import Path

import numpy as np
from scipy.spatial import cKDTree


def read_sites(cif):
    """Read a fully occupied P1 CIF. Preserve the deposited geometry."""
    import gemmi

    block = gemmi.cif.read_string(cif.decode("utf-8")).sole_block()
    symmetry = block.find_value("_symmetry_space_group_name_H-M") or block.find_value("_space_group_name_H-M_alt")
    if not symmetry or gemmi.cif.as_string(symmetry).replace(" ", "").upper() != "P1":
        raise ValueError("Supply an explicit P1 expansion of the deposited structure")
    occupancy = block.find_values("_atom_site_occupancy")
    if any(abs(gemmi.cif.as_number(value) - 1.) > 1e-7 or not np.isfinite(gemmi.cif.as_number(value)) for value in occupancy):
        raise ValueError("Resolve partial or unknown occupancy before pore-wall analysis")
    for disorder_tag in ("_atom_site_disorder_group", "_atom_site_disorder_assembly"):
        if any(str(value) not in (".", "?", "0") for value in block.find_values(disorder_tag)):
            raise ValueError("Resolve crystallographic disorder before pore-wall analysis")
    sites = list(block.find("_atom_site_", ["type_symbol", "fract_x", "fract_y", "fract_z"]))
    symbols = np.asarray([row[0] for row in sites])
    fractional = np.mod(np.asarray([[gemmi.cif.as_number(row[i]) for i in (1,2,3)] for row in sites]), 1.)
    if not len(sites) or not np.all(np.isfinite(fractional)):
        raise ValueError("Invalid fractional atom coordinates")
    params = ("length_a", "length_b", "length_c", "angle_alpha", "angle_beta", "angle_gamma")
    cell = gemmi.UnitCell(*(gemmi.cif.as_number(block.find_value("_cell_" + name)) for name in params))
    basis = np.asarray(cell.orth.mat.tolist()).T
    if not np.all(np.isfinite(basis)) or np.linalg.det(basis) <= 0:
        raise ValueError("Crystal must have finite positive volume")
    return symbols, fractional, basis


def clearance_index(symbols, fractional, basis, radii, max_clearance):
    """Include every periodic image that could contribute within the requested shell."""
    if set(symbols) - radii.keys():
        raise ValueError("Supply a declared van der Waals radius for every atom type")
    if max_clearance <= 0 or any(not np.isfinite(r) or r <= 0 for r in radii.values()):
        raise ValueError("Invalid atomic or probe radius")
    # Rows of the cell matrix are the basis vectors. The reciprocal column norms are inverse face heights.
    reach = max_clearance + max(radii[k] for k in symbols)
    copies = np.ceil(reach * np.linalg.norm(np.linalg.inv(basis), axis=0)).astype(int)
    if np.prod(2 * copies + 1) * len(symbols) > 8_000_000:
        raise ValueError("Periodic image index exceeds the bounded local instrument")
    shifts = np.array(list(product(*(range(-n,n+1) for n in copies))))
    trees = {}
    for kind in sorted(set(symbols)):
        images = (fractional[symbols==kind,None,:]+shifts).reshape(-1,3) @ basis
        trees[kind] = cKDTree(images)
    return trees


def nearest_surface(points, trees, radii, max_clearance):
    """Return signed clearance to atomic spheres and the closest element for a Cartesian query."""
    labels = list(trees)
    distances = np.column_stack([trees[k].query(points, distance_upper_bound=max_clearance+radii[k])[0] - radii[k]
                                 for k in labels])
    winners = distances.argmin(axis=1)
    return distances[np.arange(len(points)), winners], np.asarray(labels)[winners]


def measure(cif, design):
    symbols, fractional, basis = read_sites(cif)
    radii = design["atomic_radii_A"]
    probes = design["probes_A"]
    depth = design["shell_width_A"]
    seeds = design["sampling_seeds"]
    size = design["points_per_seed"]
    if (not probes or len(set(probes)) != len(probes) or min(probes) <= 0 or depth <= 0 or
            len(seeds) < 2 or len(seeds) != len(set(seeds)) or not 128 <= size <= 1_000_000):
        raise ValueError("Invalid sampling design")
    maximum = max(probes) + depth
    trees = clearance_index(symbols, fractional, basis, radii, maximum)
    blocks = []
    for seed in seeds:
        rng = np.random.default_rng(seed)
        points = rng.random((size,3)) @ basis
        clearance, nearest = nearest_surface(points, trees, radii, maximum)
        counts = {}
        for probe in probes:
            shell = (clearance >= probe) & (clearance < probe + depth)
            if int(shell.sum()) < design["min_wall_points_per_seed"]:
                raise ValueError("Insufficient wall samples for one probe and seed")
            counts[str(probe)] = {"wall_points":int(shell.sum()),
                                  "by_element":dict(Counter(nearest[shell].tolist()))}
        blocks.append({"sampling_seed":seed, "probes":counts})
    return {"unit_cell_volume_A3":float(np.linalg.det(basis)), "atom_counts":dict(Counter(symbols.tolist())),
            "blocks":blocks, "scope":"Volume fraction of specified shell by nearest atomic surface, including disconnected voids."}
