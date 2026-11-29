"""Resolve scoped building-block names and characterize explicit molecular graphs."""
from hashlib import sha256
import json
import unicodedata
from itertools import combinations
from pathlib import Path

from rdkit import Chem, rdBase
from rdkit.Chem import Crippen, Descriptors, rdMolDescriptors


# Each match starts at one chemical center. Count distinct centers to avoid
# double counting equivalent oxygens in symmetric groups.
PATTERNS = {
    "aldehyde": "[CX3H1](=[OX1])[#6]",
    "primary_carbon_amine": "[NX3H2;+0;!$(N-[C,S,P]=[O,S,N])]-[#6]",
    "carboxylic_acid": "[CX3](=[OX1])[OX2H1]",
    "carboxylate": "[CX3](=[OX1])[O-]",
    "boronic_acid": "[BX3]([OX2H1])([OX2H1])-[#6]",
    "phenolic_hydroxyl": "[OX2H1]-[c]",
    "nitrile": "[CX2]#[NX1]",
    "pyridine_like_nitrogen": "[nH0;+0;X2;r6]",
}
QUERIES = {name: Chem.MolFromSmarts(smarts) for name, smarts in PATTERNS.items()}
# Organic descriptor scope includes common main-group elements, halogens and Se.
SUPPORTED = {1, 5, 6, 7, 8, 9, 14, 15, 16, 17, 34, 35, 53}


def normalized(value):
    """Preserve primes, charge, stereochemical punctuation and locants."""
    if not isinstance(value, str) or not value.strip():
        raise ValueError("Supply a nonempty chemical name")
    return " ".join(unicodedata.normalize("NFC", value).strip().split()).casefold()


def molecule(smiles):
    if not isinstance(smiles, str) or not smiles.strip():
        return None
    settings = Chem.SmilesParserParams()
    settings.parseName = False
    settings.allowCXSMILES = False
    with rdBase.BlockLogs():
        return Chem.MolFromSmiles(smiles, settings)


def profile(smiles):
    mol = molecule(smiles)
    if mol is None:
        raise ValueError("An explicit, valid SMILES is required")
    components = Chem.GetMolFrags(mol)
    atoms = {atom.GetAtomicNum() for atom in mol.GetAtoms()}
    canonical = Chem.MolToSmiles(mol, isomericSmiles=True)
    with rdBase.BlockLogs():
        key = Chem.MolToInchiKey(mol)
    result = dict(rdkit_version=rdBase.rdkitVersion, canonical_isomeric_smiles=canonical,
                  standard_inchikey=key or None, formula=rdMolDescriptors.CalcMolFormula(mol),
                  formal_charge=Chem.GetFormalCharge(mol), component_count=len(components),
                  stereoelements=[dict(type=str(s.type), specified=str(s.specified))
                                  for s in Chem.FindPotentialStereo(mol)])
    if len(components) != 1 or not (6 in atoms and atoms <= SUPPORTED):
        result.update(status="outside_single_organic_molecule", functional_group_counts=None)
        return result
    centers = {name: sorted({m[0] for m in mol.GetSubstructMatches(query)})
               for name, query in QUERIES.items()}
    counts = {name: len(indices) for name, indices in centers.items()}
    paths = {name: sorted(len(Chem.GetShortestPath(mol, a, b)) - 1 for a, b in combinations(indices, 2))
             for name, indices in centers.items() if len(indices) >= 2}
    result.update(status="profiled", functional_group_counts=counts,
                  like_group_center_distances_bonds=paths,
                  molar_mass_g_mol=Descriptors.MolWt(mol),
                  topological_polar_surface_area_A2=rdMolDescriptors.CalcTPSA(mol),
                  calculated_fragment_logP=Crippen.MolLogP(mol),
                  aromatic_ring_count=rdMolDescriptors.CalcNumAromaticRings(mol))
    return result


def procedure():
    return {"method_sha256": sha256(Path(__file__).read_bytes()).hexdigest(), "rdkit": rdBase.rdkitVersion,
            "schema":"free-molecular-graph/1"}


def digest(data):
    return sha256(json.dumps(data, sort_keys=True, separators=(",",":"), allow_nan=False).encode()).hexdigest()


def qualified_profile(smi, entry=None):
    if entry is None:
        return profile(smi), "calculated"
    mol = molecule(smi)
    if mol is None:
        raise ValueError("Invalid graph in profile request")
    value = entry["measurement"]
    identity = Chem.MolToSmiles(mol, isomericSmiles=True)
    if (entry["procedure"] != procedure() or entry["sha256"] != digest(value)
            or value["canonical_isomeric_smiles"] != identity or value["rdkit_version"] != rdBase.rdkitVersion):
        raise ValueError("Precomputed graph, measurement or procedure differs")
    return value, "precomputed"


def lookup(packet, name, collection="both"):
    key = normalized(name)
    if packet["schema"] != "gasophore-linker-scope/1" or key not in packet["queries"]:
        raise ValueError("Query is outside the supplied evidence scope")
    if collection not in {"COF", "MOF", "both"}:
        raise ValueError("Choose COF, MOF or both")
    rows = [r for r in packet["queries"][key] if collection == "both" or r["collection"] == collection]
    graph_groups = {}
    unresolved = []
    for r in rows:
        mol = molecule(r.get("smiles"))
        evidence = {k: v for k, v in r.items() if k != "smiles"}
        if mol is None:
            unresolved.append(dict(evidence, reason="invalid_SMILES" if r.get("smiles") else "missing_SMILES"))
            continue
        smi = Chem.MolToSmiles(mol, isomericSmiles=True)
        graph_groups.setdefault(smi, []).append(evidence)
    candidates = []
    for smi, evidence in sorted(graph_groups.items()):
        value, origin = qualified_profile(smi, packet.get("profiles", {}).get(smi))
        candidates.append(dict(profile=value, profile_origin=origin, evidence=evidence))
    if len(candidates) > 1:
        status = "ambiguous"
    elif not rows:
        status = "no_catalog_match"
    elif not candidates:
        status = "missing_graph"
    elif unresolved:
        status = "partially_resolved"
    else:
        status = "one_graph"
    return dict(status=status, query=name, collection=collection, candidates=candidates,
                unresolved=unresolved, source_sha256=packet["source_sha256"])


def measure(request, bound):
    if request["action"] == "linker_profile":
        entry = json.loads(bound["molecule"])
        value, origin = qualified_profile(entry["smiles"], entry.get("profile_entry"))
        return dict(value, profile_origin=origin)
    if request["action"] == "linker_lookup":
        return lookup(json.loads(bound["catalog"]), request["name"], request.get("collection", "both"))
    raise ValueError("Unknown linker operation")
