"""Read a source-verified molecular gas solubility on a stated water basis."""
import hashlib
import json

from decimal import Decimal as D
import math

def checks(data):
    density=D(data["water_density_kg_m3"])
    T=data["temperature_K"]
    result={}
    for gas,item in data["gases"].items():
        A,B,C=map(float,item["fit_coefficients"])
        fitted=math.exp(A+B/T+C*math.log(T))
        selected=D(item["Hcp_mol_m3_Pa"])
        if D(format(fitted,".2g"))!=selected:
            raise ValueError("Independent evaluation of the measured-source fit differs at source precision")
        # Hcp = aqueous molar concentration / gas partial pressure. One bar equals 100,000 Pa.
        volume_to_mass=selected*100000/density
        errors=[]
        for value,_,_ in item["nist_rows"]:
            m=D(value)
            volume=m*density/100000
            errors.append(abs(volume*100000/density/m-1))
        theoretical_back=volume_to_mass*density/100000
        errors.append(abs(theoretical_back/selected-1))
        if max(errors)>D("1e-24"):
            raise ValueError("Concentration/pressure convention conversion failed")
        result[gas]=dict(evaluated_fit_mol_m3_Pa=fitted,converted_mol_kg_bar_two_significant_digits=
                         format(volume_to_mass,".2g"),maximum_relative_round_trip_error=str(max(errors)),
                         evaluated_fit_relative_to_printed=float(fitted/float(selected)-1))
    return result


def solubility(request, source_bytes):
    record = json.loads(source_bytes)
    source = record["source"]
    encoded = json.dumps(source, sort_keys=True, ensure_ascii=True, separators=(",", ":")).encode()
    if hashlib.sha256(encoded).hexdigest() != record["source_table_projection_sha256"]:
        raise ValueError("Water reference content differs from its recorded source digest")
    if request["solvent"] != source["solvent"] or request["temperature_K"] != source["temperature_K"]:
        raise ValueError("The bound reference has no measurement at this solvent and temperature")
    gas = request["gas"]
    if gas not in source["gases"]:
        raise ValueError("No molecular species with this identifier in the water reference")
    reproduced = checks(source)
    if reproduced != record["checks"]:
        raise ValueError("The source fit or unit conversion differs from the recorded check")
    item = source["gases"][gas]
    return {
        "species": gas, "solvent": source["solvent"], "temperature_K": source["temperature_K"],
        "observable": "Infinite-dilution molecular gas solubility in pure water",
        "concentration_per_partial_pressure_mol_m3_Pa": float(item["Hcp_mol_m3_Pa"]),
        "molality_per_partial_pressure_mol_kg_bar": float(reproduced[gas]["converted_mol_kg_bar_two_significant_digits"]),
        "reported_significant_digits": 2, "experimental_source": item["measured_doi"],
        "comparison_rows": len(item["nist_rows"]), "fit_source": item["sander_url"],
        "basis": "Molecular solute. A separate ionization calculation is required for total dissolved sulfide."
    }
