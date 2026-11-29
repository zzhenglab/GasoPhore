"""Calculate molecular isotope envelopes and stoichiometric label balances."""
from collections import Counter, defaultdict
import json

from .linker_chemistry import Chem, molecule, rdBase
from rdkit.Chem import rdMolDescriptors

ELECTRON_MASS_U = 0.000548579909065
TABLE = Chem.GetPeriodicTable()


def explicit_graph(smiles):
    mol = molecule(smiles)
    if mol is None or mol.GetNumAtoms() > 256:
        raise ValueError("Supply a valid graph with at most 256 explicit atoms")
    mol = Chem.AddHs(mol)
    if mol.GetNumAtoms() > 512 or any(a.GetAtomicNum() == 0 for a in mol.GetAtoms()):
        raise ValueError("Resolve every atom and use at most 512 atoms including hydrogen")
    return mol


def atom_inventory(smiles):
    mol = explicit_graph(smiles)
    elements = Counter(a.GetSymbol() for a in mol.GetAtoms())
    labels = Counter(f'{a.GetIsotope()}{a.GetSymbol()}' for a in mol.GetAtoms() if a.GetIsotope())
    return mol, dict(sorted(elements.items())), dict(sorted(labels.items()))


def isotope_distribution(atomic_number, label):
    if label:
        mass = TABLE.GetMassForIsotope(atomic_number, label)
        if mass <= 0:
            raise ValueError("The isotope is absent from the installed atomic-mass table")
        return [(label, mass, 1.)]
    choices = [(n, TABLE.GetMassForIsotope(atomic_number, n), TABLE.GetAbundanceForIsotope(atomic_number, n)/100.)
               for n in range(1, 301) if TABLE.GetAbundanceForIsotope(atomic_number, n) > 0]
    if not choices:
        raise ValueError("Specify an isotope for an element without a natural-abundance table")
    total = sum(p for _, _, p in choices)
    return [(n, mass, p/total) for n, mass, p in choices]


def composition(smiles, maximum_nominal_shift=12):
    if type(maximum_nominal_shift) is not int or not 0 <= maximum_nominal_shift <= 32:
        raise ValueError("Choose a maximum nominal isotope shift from 0 to 32")
    mol, elements, labels = atom_inventory(smiles)
    # Each bin retains total probability and its mass-weighted first moment.
    states = {0: (1., 0.)}
    for atom in mol.GetAtoms():
        choices = isotope_distribution(atom.GetAtomicNum(), atom.GetIsotope())
        lightest = min(n for n, _, _ in choices)
        following = defaultdict(lambda: [0., 0.])
        for old_shift, (old_p, old_moment) in states.items():
            for mass_number, mass, probability in choices:
                shift = old_shift + mass_number - lightest
                if shift <= maximum_nominal_shift:
                    following[shift][0] += old_p * probability
                    following[shift][1] += probability * (old_moment + old_p * mass)
        states = dict(following)
    charge = Chem.GetFormalCharge(mol)
    peaks = [dict(nominal_shift=n, probability=p, centroid_mass_u=moment/p-charge*ELECTRON_MASS_U)
             for n, (p, moment) in sorted(states.items()) if p > 0]
    return dict(canonical_isomeric_smiles=Chem.MolToSmiles(Chem.RemoveHs(mol), isomericSmiles=True),
                formula=rdMolDescriptors.CalcMolFormula(mol), rdkit_version=rdBase.rdkitVersion,
                elemental_counts=elements, explicit_isotope_counts=labels, formal_charge=charge,
                exact_mass_most_abundant_unlabeled_isotopes_u=rdMolDescriptors.CalcExactMolWt(mol),
                mass_basis="Neutral atomic isotope masses minus formal charge times electron mass; no ion-source adduct is added.",
                envelope_basis="Nominal bins relative to the lightest natural isotope of each unlabeled atom. Explicit isotope labels have probability one. Bin masses are centroids of unresolved isotopologues.",
                abundance_source="Installed RDKit periodic table; unlabeled atoms use its normalized natural abundances.",
                maximum_nominal_shift=maximum_nominal_shift, peaks=peaks,
                retained_probability=sum(row["probability"] for row in peaks))


def balance(packet):
    if not isinstance(packet, dict) or set(packet) != {"species", "reactions"}:
        raise ValueError("Supply species SMILES and explicit stoichiometric reactions")
    if not isinstance(packet["species"], dict) or not 1 <= len(packet["species"]) <= 32:
        raise ValueError("Use one to 32 identified molecular species")
    if not isinstance(packet["reactions"], list) or not 1 <= len(packet["reactions"]) <= 64:
        raise ValueError("Use one to 64 explicitly specified reactions")
    inventories = {name: atom_inventory(smiles) for name, smiles in packet["species"].items()}
    rows = []
    for reaction in packet["reactions"]:
        if not isinstance(reaction, dict) or set(reaction) != {"id", "reactants", "products"}:
            raise ValueError("Each reaction needs id, reactants and products")
        counts, labels, charge = Counter(), Counter(), 0
        for side, sign in (("reactants", -1), ("products", 1)):
            if not isinstance(reaction[side], dict) or not reaction[side]:
                raise ValueError("Each reaction side needs explicit species coefficients")
            for species, coefficient in reaction[side].items():
                if species not in inventories or type(coefficient) is not int or not 1 <= coefficient <= 100:
                    raise ValueError("Use positive integer coefficients for declared species")
                mol, elements, isotopes = inventories[species]
                for key, value in elements.items(): counts[key] += sign * coefficient * value
                for key, value in isotopes.items(): labels[key] += sign * coefficient * value
                charge += sign * coefficient * Chem.GetFormalCharge(mol)
        delta = {k: v for k, v in sorted(counts.items()) if v}
        label_delta = {k: v for k, v in sorted(labels.items()) if v}
        rows.append(dict(id=reaction["id"], product_minus_reactant_elements=delta,
                         product_minus_reactant_explicit_labels=label_delta,
                         product_minus_reactant_charge=charge, balanced=not (delta or label_delta or charge)))
    return dict(rdkit_version=rdBase.rdkitVersion, reactions=rows, all_balanced=all(r["balanced"] for r in rows),
                scope="Atom, explicit-isotope and charge accounting for supplied reactions. Atom routing and reaction kinetics are not inferred.")


def measure(request, bound):
    if request["action"] == "isotope_composition":
        return composition(json.loads(bound["molecule"])["smiles"], request.get("maximum_nominal_shift", 12))
    if request["action"] == "isotope_balance":
        return balance(json.loads(bound["network"]))
    raise ValueError("Unknown isotope accounting action")
