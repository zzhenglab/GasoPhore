"""Expose winding topology and channel or pocket volumes for a bounded periodic probe grid."""
from math import prod

import gemmi
import numpy as np

from .pore_connectivity import measure_grid
from .pore_wall import read_sites


def measure(cif, chemistry, spacing, offset):
    def positive(value):
        return isinstance(value,(int,float)) and not isinstance(value,bool) and np.isfinite(value) and value>0
    probes = chemistry["probes_A"]
    if not isinstance(probes,list) or not probes or not all(positive(p) for p in probes) or len(set(probes))!=len(probes):
        raise ValueError("Supply distinct positive finite probe radii in angstrom")
    if not positive(spacing) or not positive(chemistry["shell_width_A"]):
        raise ValueError("Grid spacing and shell thickness must be positive angstrom values")
    if not isinstance(offset,list) or len(offset)!=3 or any(isinstance(x,bool) or not isinstance(x,(float,int))
            or not 0<=x<1 for x in offset):
        raise ValueError("Supply three fractional grid offsets in [0, 1)")
    elements, fractional, cell=read_sites(cif)
    radii=chemistry["atomic_radii_A"]
    if not isinstance(radii,dict) or any(e not in radii or not positive(radii[e]) for e in set(elements)):
        raise ValueError("Supply a finite positive van der Waals radius for each CIF element")
    block=gemmi.cif.read_string(cif.decode("utf-8")).sole_block()
    for tag in ("_symmetry_equiv_pos_as_xyz","_space_group_symop_operation_xyz"):
        if any(gemmi.Op(gemmi.cif.as_string(op))!=gemmi.Op("x,y,z") for op in block.find_values(tag)):
            raise ValueError("Resolve contradictory P1 symmetry and symmetry operators")
    if len(np.unique(fractional,axis=0))!=len(elements):
        raise ValueError("Resolve coincident atom sites before interpreting channel wall chemistry")
    shape=[int(np.ceil(length/spacing)) for length in np.linalg.norm(cell,axis=1)]
    if min(shape)<=2 or prod(shape)>3_000_000:
        raise ValueError("The grid requires three or more sites per axis and at most three million sites per cell")
    volume=float(np.linalg.det(cell))
    result={}
    empty=dict(accessible_sites=0,shell_sites=0,nitrogen_sites=0,nitrogen_fraction=None)
    for p in probes:
        design=dict(chemistry,probes_A=[p])
        try:
            row=measure_grid(cif,design,spacing,offset)["by_radius"][str(p)]
        except ValueError as e:
            if str(e)!="No probe-accessible grid sites":
                raise
            row={k:empty.copy() for k in ("all","through_channel","finite_pocket")}
            row["components_by_winding_rank"]={str(k):0 for k in range(4)}
        for group in ("all","through_channel","finite_pocket"):
            fraction=row[group]["accessible_sites"]/prod(shape)
            row[group].update(fraction_of_cell=fraction,volume_A3_per_cell=volume*fraction)
        result[str(p)]=row
    return dict(method="Finite-radius periodic grid with unobstructed six-neighbor segments and integer lattice windings",
                grid_shape=shape,unit_cell_volume_A3=volume,probe_radii_A=probes,grid_spacing_A=spacing,
                grid_offset=offset,by_probe=result)
