"""Classify probe-accessible crystal-grid sites by winding under periodic boundary conditions."""
from collections import defaultdict, deque
from itertools import chain

import numpy as np
from scipy.sparse import coo_matrix
from scipy.sparse.csgraph import connected_components

from .pore_wall import clearance_index, nearest_surface, read_sites


def classify_components(active, edges):
    """Identify components and their independent lattice translations from axis-aligned edges."""
    active_ids = np.flatnonzero(active.ravel())
    if not len(active_ids):
        raise ValueError("No probe-accessible grid sites")
    indices = np.full(active.size, -1, dtype=int)
    indices[active_ids] = np.arange(len(active_ids))
    interior_a, interior_b, boundary = [], [], []
    for axis, (a, b, cross) in enumerate(edges):
        interior_a.append(indices[a[~cross]])
        interior_b.append(indices[b[~cross]])
        boundary.append((axis, indices[a[cross]], indices[b[cross]]))
    left, right = np.concatenate(interior_a), np.concatenate(interior_b)
    graph = coo_matrix((np.ones(len(left), dtype=bool), (left,right)), shape=(len(active_ids), len(active_ids)))
    n, interior = connected_components(graph, directed=False)
    neighbors = defaultdict(set)
    eye = np.eye(3, dtype=int)
    for axis, a, b in boundary:
        for first, second in set(zip(interior[a].tolist(), interior[b].tolist())):
            neighbors[first].add((second, tuple(eye[axis])))
            neighbors[second].add((first, tuple(-eye[axis])))
    ranks = np.full(n, -1, dtype=int)
    components = []
    for source in range(n):
        if ranks[source] >= 0:
            continue
        seen = {source:np.zeros(3, dtype=int)}
        queue = deque([source])
        winding = set()
        while queue:
            u = queue.popleft()
            for v, delta in neighbors[u]:
                target = seen[u] + delta
                if v in seen:
                    diff = target - seen[v]
                    if np.any(diff):
                        winding.add(tuple(diff))
                else:
                    seen[v] = target
                    queue.append(v)
        rank = int(np.linalg.matrix_rank(np.asarray(sorted(winding)))) if winding else 0
        ranks[list(seen)] = rank
        components.append(rank)
    per_point = np.full(active.size, -1, dtype=int)
    per_point[active_ids] = ranks[interior]
    return per_point.reshape(active.shape), components


def edge_clear(starts, step, trees, radii, probe):
    """Check the closest approach of each straight segment to each nearby atomic center."""
    length_squared = float(np.dot(step,step))
    midpoints = starts + step/2
    valid = np.ones(len(starts), dtype=bool)
    for element, tree in trees.items():
        near = tree.query_ball_point(midpoints, probe + radii[element] + .5 * length_squared**.5)
        counts = np.fromiter(map(len,near),dtype=int,count=len(near))
        site = np.repeat(np.arange(len(near)), counts)
        if not len(site):
            continue
        atom = np.fromiter(chain.from_iterable(near), dtype=int, count=len(site))
        delta = tree.data[atom] - starts[site]
        fraction = np.clip(np.einsum("ij,j->i",delta,step)/length_squared,0,1)
        offset = delta - fraction[:,None]*step
        blocked = np.einsum("ij,ij->i",offset,offset) < (probe+radii[element])**2
        valid[site[blocked]] = False
    return valid


def measure_grid(cif, chemistry, spacing, phase):
    elements, fractional, cell = read_sites(cif)
    radii, probes = chemistry["atomic_radii_A"], chemistry["probes_A"]
    width = chemistry["shell_width_A"]
    shape = np.ceil(np.linalg.norm(cell,axis=1)/spacing).astype(int)
    if min(shape) <= 2 or np.prod(shape) > 3_000_000:
        raise ValueError("Grid lies outside the bounded local implementation")
    if np.any(np.asarray(phase) < 0) or np.any(np.asarray(phase) >= 1):
        raise ValueError("Fractional grid offsets must be in [0, 1)")
    index = np.indices(shape).reshape(3,-1).T
    # Edges crossing a cell face extend one mesh step beyond the unit cell.
    limit = max(probes) + width + spacing
    trees = clearance_index(elements, fractional, cell, radii, limit)
    points = ((index+phase)/shape) @ cell
    clearance, nearest = nearest_surface(points, trees, radii, limit)
    ids = np.arange(len(index)).reshape(shape)
    result = {}
    for probe in probes:
        free = (clearance >= probe).reshape(shape)
        edges = []
        for axis in range(3):
            first = np.flatnonzero((free & np.roll(free,-1,axis=axis)).ravel())
            second = np.roll(ids,-1,axis=axis).ravel()[first]
            step = cell[axis] / shape[axis]
            # Surface clearance is 1-Lipschitz. Overlapping certified endpoint
            # neighborhoods prove an unobstructed segment without an atom query.
            certified = (clearance[first]-probe) + (clearance[second]-probe) >= np.linalg.norm(step)
            uncertain = np.flatnonzero(~certified)
            for chunk in np.array_split(uncertain, max(1, int(np.ceil(len(uncertain)/10000)))):
                if len(chunk):
                    certified[chunk] = edge_clear(points[first[chunk]],step,trees,radii,probe)
            first, second = first[certified], second[certified]
            edges.append((first, second, index[first,axis] == shape[axis]-1))
        ranks, components = classify_components(free, edges)
        ranks = ranks.ravel()
        shell = (clearance >= probe) & (clearance < probe+width)
        by_class = {}
        for label, mask in [("all",ranks>=0), ("through_channel",ranks>0), ("finite_pocket",ranks==0)]:
            wall = shell & mask
            n = int((wall & (nearest=="N")).sum())
            denom = int(wall.sum())
            by_class[label] = dict(accessible_sites=int(mask.sum()), shell_sites=denom, nitrogen_sites=n,
                                   nitrogen_fraction=n/denom if denom else None)
        if any(by_class["all"][k] != by_class["through_channel"][k] + by_class["finite_pocket"][k]
               for k in ("accessible_sites","shell_sites","nitrogen_sites")):
            raise ValueError("Connected channels and finite pockets must partition all accessible points")
        result[str(probe)] = dict(components_by_winding_rank={str(i):components.count(i) for i in range(4)}, **by_class)
    return dict(shape=shape.tolist(), actual_max_step_A=float(max(np.linalg.norm(cell,axis=1)/shape)),
                points=int(np.prod(shape)), by_radius=result)
