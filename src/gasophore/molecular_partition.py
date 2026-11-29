"""Resolve measured free-molecule distribution under an explicitly matched solvent pair and pH."""
from collections import defaultdict
import gzip
from hashlib import sha256
import json
import math

from .linker_chemistry import Chem, Crippen, molecule, rdBase

ASSAY_SHA256 = "286bbd41f2a7947d92b38c8d14122d24e46403340db7b45b9ec2ac23848080b3"
PAYLOAD_SHA256 = "fc48cb3005878384e450bc66b0e792bc13ee2f917a3284750c2b0462cbb87107"


def assay_payload(raw):
    """Use one identity for the qualified archive and its CLI-expanded JSON."""
    digest = sha256(raw).hexdigest()
    if digest == ASSAY_SHA256:
        return gzip.decompress(raw)
    if digest != PAYLOAD_SHA256:
        raise ValueError("The assay bytes differ from the qualified ChEMBL deposition")
    return raw


def read_assay(raw):
    source = json.loads(assay_payload(raw))
    if source["rdkit"] != rdBase.rdkitVersion:
        raise ValueError("Requalify the molecular identity projection for this RDKit version")
    return source


def quantitative_value(row):
    if (row["standard_type"] != "LogD7.4" or row["potential_duplicate"] or row["data_validity_comment"]
            or row["relation"] not in (None, "=") or row["standard_relation"] not in (None, "=")):
        return None
    try:
        value = float(row["standard_value"])
    except (TypeError, ValueError):
        return None
    return value if math.isfinite(value) else None


def grouped_measurements(assay):
    grouped = defaultdict(list)
    for row in assay["records"]:
        if row["graph"] and quantitative_value(row) is not None:
            grouped[row["graph"]].append(row)
    return grouped


def lookup(smiles, pH, phases, assay, measurements=None):
    if type(pH) not in (int, float) or not math.isfinite(pH) or not 0 <= pH <= 14:
        raise ValueError("Supply the numeric aqueous pH for this assay")
    if type(phases) is not list or len(phases) != 2 or not all(isinstance(p, str) and p.strip() for p in phases):
        raise ValueError("Supply numerator and denominator phases in order")
    mol = molecule(smiles)
    if mol is None:
        raise ValueError("Supply a valid free-molecule SMILES")
    graph = Chem.MolToSmiles(mol, isomericSmiles=True)
    result = dict(assay=assay["assay"], deposit=assay["deposit"], source=assay["source"],
                  canonical_isomeric_smiles=graph, requested_phases=phases, requested_pH=pH,
                  assay_phases=assay["phases"], assay_pH=assay["pH"], observations=[])
    if len(Chem.GetMolFrags(mol)) != 1 or not any(a.GetAtomicNum()==6 for a in mol.GetAtoms()):
        return dict(result, status="outside_single_carbon_containing_graph")
    result["calculated_fragment_logP"] = float(Crippen.MolLogP(mol))
    if phases != assay["phases"] or pH != assay["pH"]:
        return dict(result, status="different_assay_conditions")
    if measurements is None:
        measurements = grouped_measurements(assay)
    for row in measurements.get(graph, []):
        result["observations"].append(dict(activity_id=row["activity_id"], molecule_chembl_id=row["molecule_chembl_id"],
                                           measured_logD=quantitative_value(row), relation=row["standard_relation"]))
    return dict(result, status="exact_graph_measured" if result["observations"] else "no_exact_assay_measurement")


def measure(request, bound):
    source = read_assay(bound["assay"])
    return lookup(json.loads(bound["molecule"])["smiles"], request["pH"], request["phases"], source)
