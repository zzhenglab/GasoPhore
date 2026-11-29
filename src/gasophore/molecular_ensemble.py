"""Calculate free-molecule descriptors and reproducible conformer ensembles."""
import json
import math
from hashlib import sha256
from pathlib import Path

from .linker_chemistry import Chem, digest, molecule, profile, rdBase
from rdkit.Chem import AllChem, rdFingerprintGenerator, rdMolAlign, rdMolDescriptors


def graph(smiles):
    mol = molecule(smiles)
    if mol is None or len(Chem.GetMolFrags(mol)) != 1 or mol.GetNumAtoms() > 128:
        raise ValueError("Supply one valid molecular graph with at most 128 explicit atoms")
    return mol


def descriptors(smiles):
    """Extend the existing linker profile with hydrogen bonding and fingerprints."""
    mol = graph(smiles)
    result = profile(smiles)
    if result["status"] != "profiled":
        raise ValueError("This descriptor procedure requires a supported organic molecular graph")
    generator = rdFingerprintGenerator.GetMorganGenerator(radius=2, fpSize=2048, includeChirality=True)
    bits = generator.GetFingerprint(mol)
    return dict(result, hydrogen_bond_donors=rdMolDescriptors.CalcNumHBD(mol),
                hydrogen_bond_acceptors=rdMolDescriptors.CalcNumHBA(mol),
                rotatable_bonds=rdMolDescriptors.CalcNumRotatableBonds(mol),
                heavy_atoms=mol.GetNumHeavyAtoms(), fraction_C_sp3=rdMolDescriptors.CalcFractionCSP3(mol),
                fingerprint=dict(method="Morgan", radius=2, bits=2048, include_chirality=True,
                                 on_bits=list(bits.GetOnBits())),
                scope="Descriptors of the supplied free molecular graph and chemical form.")


def descriptor_procedure():
    return dict(schema="molecular-descriptor-extension/1", rdkit_version=rdBase.rdkitVersion,
                adapter_sha256=sha256(Path(__file__).read_bytes()).hexdigest())


def descriptor_entry(smiles):
    value = descriptors(smiles)
    return dict(procedure=descriptor_procedure(), measurement=value, measurement_sha256=digest(value))


def qualified_descriptors(source):
    entry = source.get("descriptor_entry")
    if entry is None:
        return dict(descriptors(source["smiles"]), origin="calculated")
    value = entry["measurement"]
    if (entry["procedure"] != descriptor_procedure() or entry["measurement_sha256"] != digest(value)
            or value["canonical_isomeric_smiles"] != Chem.MolToSmiles(graph(source["smiles"]), isomericSmiles=True)
            or value["rdkit_version"] != rdBase.rdkitVersion):
        raise ValueError("Precomputed descriptor identity, method or numerical values differ")
    return dict(value, origin="precomputed")


def ensemble(smiles, conformers=16, seed=20317, max_iterations=500):
    """Embed ETKDGv3 geometries and minimize them with MMFF94s on one thread."""
    if type(conformers) is not int or not 1 <= conformers <= 64:
        raise ValueError("Request 1 to 64 conformers")
    if type(seed) is not int or not 0 <= seed <= 2147483647:
        raise ValueError("Supply a nonnegative signed 32-bit random seed")
    if type(max_iterations) is not int or not 1 <= max_iterations <= 1000:
        raise ValueError("Request 1 to 1000 minimization iterations")
    initial = graph(smiles)
    canonical = Chem.MolToSmiles(initial, isomericSmiles=True)
    # Canonical atom order makes an equivalent SMILES produce the same seeded run.
    mol = Chem.AddHs(graph(canonical))
    if mol.GetNumAtoms() > 256 or mol.GetNumHeavyAtoms() > 64:
        raise ValueError("The local conformer instrument supports at most 64 heavy atoms and 256 total atoms")
    if Chem.GetFormalCharge(mol) or any(a.GetNumRadicalElectrons() for a in mol.GetAtoms()):
        raise ValueError("Use a separately qualified electronic model for charged or radical species")
    if any(s.specified == Chem.StereoSpecified.Unspecified for s in Chem.FindPotentialStereo(mol)):
        raise ValueError("Specify stereochemistry before generating a molecular ensemble")
    if not AllChem.MMFFHasAllMoleculeParams(mol):
        raise ValueError("MMFF94s has incomplete atom types for this graph")
    settings = AllChem.ETKDGv3()
    settings.randomSeed = seed
    settings.numThreads = 1
    settings.maxIterations = 500
    settings.pruneRmsThresh = 0.25
    settings.onlyHeavyAtomsForRMS = True
    settings.enforceChirality = True
    settings.trackFailures = True
    ids = list(AllChem.EmbedMultipleConfs(mol, conformers, settings))
    if not ids:
        raise ValueError("ETKDGv3 returned no geometry")
    optimized = AllChem.MMFFOptimizeMoleculeConfs(mol, numThreads=1, maxIters=max_iterations,
                                                mmffVariant="MMFF94s")
    if len(optimized) != len(ids):
        raise ValueError("The optimizer returned a different conformer count")
    rows = []
    for cid, (status, energy) in zip(ids, optimized, strict=True):
        coordinates = mol.GetConformer(cid).GetPositions().tolist()
        if not math.isfinite(energy) or not all(math.isfinite(v) for row in coordinates for v in row):
            raise ValueError("The numerical instrument returned a nonfinite result")
        rows.append(dict(id=cid, converged=status == 0, native_status=int(status),
                         energy_kcal_mol=float(energy), coordinates_A=coordinates))
    valid = [r for r in rows if r["converged"]]
    minimum = min((r["energy_kcal_mol"] for r in valid), default=None)
    for row in rows:
        row["relative_energy_kcal_mol"] = row["energy_kcal_mol"] - minimum if row["converged"] else None
    rows.sort(key=lambda row: (not row["converged"], row["energy_kcal_mol"], row["id"]))
    representatives = []
    heavy = Chem.RemoveHs(mol)
    for row in rows:
        if not row["converged"]:
            row["representative_id"] = None
            continue
        match = next((cid for cid in representatives if rdMolAlign.GetBestRMS(
            Chem.Mol(heavy), heavy, prbId=row["id"], refId=cid, maxMatches=1000) < 0.25), None)
        if match is None:
            match = row["id"]
            representatives.append(match)
        row["representative_id"] = match
    return dict(canonical_isomeric_smiles=canonical, rdkit_version=rdBase.rdkitVersion,
                formula=rdMolDescriptors.CalcMolFormula(mol),
                method=dict(embedding="ETKDGv3", force_field="MMFF94s", seed=seed, threads=1,
                            requested_conformers=conformers, prune_heavy_atom_RMS_A=0.25,
                            maximum_embed_iterations=500, maximum_minimization_iterations=max_iterations),
                atoms=[dict(element=a.GetSymbol(), isotope=a.GetIsotope(), atom_map=a.GetAtomMapNum()) for a in mol.GetAtoms()],
                embedded=len(rows), converged=len(valid), status="converged_ensemble" if valid else "no_converged_conformer",
                optimized_representative_ids=representatives,
                representative_rule="Greedy lowest-energy representative at 0.25 Å symmetry-aware heavy-atom RMSD after minimization; mirror reflection is disabled.",
                conformers=rows, embedding_failure_counts=list(settings.GetFailureCounts()),
                scope="Classical free-molecule geometries and relative potential energies; solvent, framework binding and conformer free energies require separate calculations.")


def measure(request, bound):
    source = json.loads(bound["molecule"])
    if not isinstance(source, dict) or "smiles" not in source:
        raise ValueError("Bind a molecular JSON record containing smiles")
    if request["action"] == "molecular_descriptors":
        return qualified_descriptors(source)
    if request["action"] == "molecular_conformers":
        return ensemble(source["smiles"], request.get("conformers", 16), request.get("seed", 20317),
                        request.get("max_iterations", 500))
    raise ValueError("Unknown molecular ensemble action")
