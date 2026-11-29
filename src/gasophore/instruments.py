"""Versioned scientific actions with explicit inputs, evidence sources and model conditions."""
from hashlib import sha256
from importlib.util import find_spec
import shutil
import json
from pathlib import Path

from .dataset import data_directory, indices, inventory, read_reference, read_table
from .scientific_cache import obtain

# File dependencies enter the cache identity along with each requested condition.
INSTRUMENTS = {

    "exchange": ("Biology", "Integrate finite-phase molecular exchange with explicit sampling and mass accounting.", ["protocol"], []),
    "linker_profile": ("Chemistry", "Calculate an organic molecular graph's descriptors and functional groups.", ["smiles"], []),
    "isotopes": ("Chemistry", "Calculate a nominal isotope envelope for an explicit molecular graph.", ["smiles"], []),
    "gcmc_repeat": ("Materials", "Reuse an exact returned trajectory or execute a new single-thread RASPA seed.", ["material_id","gas","pressure_Pa","seed"], ["adsorption.csv.gz","frameworks.csv.gz","raspa-inputs.zip"]),
    "sources": ("General", "Find a framework, its source DOI and its prepared structure identifier.", ["query"], ["frameworks.csv.gz"]),
    "inventory": ("Materials", "Read a native pure-gas loading and its uncertainty at 298 K.", ["material_id","gas","pressure_Pa"], ["adsorption.csv.gz","frameworks.csv.gz"]),
    "structure": ("Materials", "Inspect crystal identity, geometry, charge and pore-wall chemistry.", ["material_id"], ["frameworks.csv.gz"]),
    "site_contrast": ("Chemistry", "Compare matched functional-group interventions on dilute sulfide affinity.", ["material_id"], ["site-interventions.csv"]),
    "speciation": ("Chemistry", "Calculate the dissolved sulfide fractions at 298.15 K in dilute water.", ["pH"], ["sulfide-constants.json"]),
    "release_evidence": ("Biology", "Read NO release and artery-relaxation summaries for matched CPO-27 compositions.", [], ["cpo27-release-response.csv"]),
    "assay_response": ("Biology", "Integrate two specified NO release histories under published purified-sGC calibrations.", ["initial_equivalent_nM","aqueous_loss_half_time_min","observation_time_min","release_half_times_min"], ["sgc-calibrations.json"]),
    "phase_balance": ("Chemistry", "Calculate the closed-vial equilibrium of a volatile analyte with defined phases.", ["protocol"], ["phase-references.json"]),
    "kinetics": ("Biology", "Reconcile published first-order observations with their distinct assay conditions.", [], ["kinetic-references.json"]),
    "contrast_test": ("General", "Test the registered NO-minus-CO difference against independent repeat trajectories.", [], ["hypothesis-repeats.csv"]),
}


def catalog(engine=None):
    return {name:{"domain":v[0],"purpose":v[1],"inputs":v[2]} for name,v in INSTRUMENTS.items()
            if (name!="gcmc_repeat" or engine is not None) and (name not in {"linker_profile","isotopes"} or find_spec("rdkit"))}


def calculate(name, args, directory, engine=None):

    if name=="linker_profile":
        from .linker_chemistry import profile
        return profile(args["smiles"])
    if name=="isotopes":
        from .isotope_accounting import composition
        return composition(args["smiles"])
    if name=="exchange":
        from .compartment_exchange import simulate
        result=simulate(json.dumps(args["protocol"]).encode())
        return {"endpoint":result["final_after_sampling"],"mass_residual_umol":result["max_mass_balance_error_umol"],"scope":result["scope"]}
    if name=="gcmc_repeat":
        from tempfile import TemporaryDirectory
        from .gcmc import prepare,execute
        row=inventory(args["material_id"],args["gas"],args["pressure_Pa"],data=directory)
        if row["status"]=="charge_hold":
            raise ValueError("This charge preparation failed physical admission.")
        if type(args["seed"]) is not int or not 0<args["seed"]<2**31:
            raise ValueError("Supply a positive integer seed below 2^31.")
        if args["seed"]==row["seed"] and row["absolute_loading_mmol_g"] is not None:
            return {**row,"origin":"archived trajectory"}
        with TemporaryDirectory() as temp:
            work=prepare(args["material_id"],args["gas"],args["pressure_Pa"],Path(temp)/"run",seed=args["seed"],data=directory)
            native=execute(work,engine)
        return {"origin":"new native trajectory","material_id":args["material_id"],"gas":args["gas"],"pressure_Pa":args["pressure_Pa"],
                "temperature_K":298.0,"seed":args["seed"],"measurement":native}

    if name=="sources":
        query = str(args["query"]).strip().casefold()
        if not query:
            raise ValueError("Supply a material name, identifier or DOI.")
        hosts,_ = indices(directory)
        return [{k:r[k] for k in ("material_id","material_name","family","source_doi","dataset_doi")} for r in hosts.values()
                if any(query in r[k].casefold() for k in ("material_id","material_name","source_doi"))][:30]
    if name=="inventory":
        return inventory(**args,data=directory)
    if name=="structure":
        return indices(directory)[0][args["material_id"]]
    if name=="site_contrast":
        rows=[r for r in read_table(directory,"site-interventions.csv") if r["material_id"]==args["material_id"]]
        if not rows:
            raise ValueError("No matched intervention for this material.")
        return rows
    if name=="speciation":
        from .speciation import speciation
        path=directory/"sulfide-constants.json"
        ref=json.loads(path.read_bytes())
        return speciation({**args,**{k:ref[k] for k in ("pKa1","pKa2","temperature_K")}},path.read_bytes())
    if name=="release_evidence":
        return read_table(directory,"cpo27-release-response.csv")
    if name=="assay_response":
        from .assay_response import simulate
        result=simulate(json.dumps({"kind":"hypothetical_closed_assay",**args}).encode(),(directory/"sgc-calibrations.json").read_bytes())
        return {"basis":result["assumptions"],"unit":result["product_unit"],
                "calibrations":[{"id":r["id"],"source":r["source"]} for r in result["assay_fits"]],
                "histories":[{"release_half_time_min":r["release_half_time_min"],"exposure_nM_min":r["exposure_nM_min"],
                              "product_min":{k:v[-1] for k,v in r["normalized_product_min"].items()},
                              "mass_residual_nM":r["mass_residual_nM"]} for r in result["rows"]]}
    if name=="phase_balance":
        from .acellular_measurement import equilibrate
        protocol=args["protocol"]
        ref=read_reference(directory,"phase-references.json")["species_references"][protocol["species"]]
        return equilibrate(json.dumps(protocol).encode(),json.dumps(ref).encode())
    if name=="kinetics":
        from .kinetic_evidence import compare_timescales
        return compare_timescales(read_reference(directory,"kinetic-references.json"))
    if name=="contrast_test":
        rows=read_table(directory,"hypothesis-repeats.csv")
        pairs={}
        for r in rows:
            pairs.setdefault(r["seed"],{})[r["gas"]]=r
        results=[]
        for seed, gases in pairs.items():
            a,b=gases["NO"],gases["CO"]
            delta=float(a["absolute_loading_mmol_g"])-float(b["absolute_loading_mmol_g"])
            w=sum(float(r["confidence_halfwidth_mmol_g"]) for r in (a,b))
            margin=float(a["prespecified_NO_minus_CO_margin_mmol_g"])
            results.append({"seed":int(seed),"difference_mmol_g":delta,"envelope_mmol_g":[delta-w,delta+w],"above_margin":delta-w>=margin})
        return {"material_id":rows[0]["material_id"],"pressure_Pa":30000,"temperature_K":298,"margin_mmol_g":margin,
                "independent_repeats":results,"supported_on_both":len(results)==2 and all(r["above_margin"] for r in results)}
    raise ValueError(f"Unknown scientific action {name}")


def run_skill(name, arguments, *, data=None, cache=None, engine=None):
    if name not in catalog(engine):
        raise ValueError(f"Unknown scientific action {name}")
    _,_,fields,files=INSTRUMENTS[name]
    if not isinstance(arguments,dict) or set(arguments)!=set(fields):
        raise ValueError(f"{name} requires exactly {fields}")
    directory=data_directory(data)
    identity={"model_version":"GasoPhore-1.0.0","action":name,"arguments":arguments,
              "inputs":{p:sha256((directory/p).read_bytes()).hexdigest() for p in files}}
    if name=="gcmc_repeat":
        program=shutil.which(str(engine))
        if program is None:
            raise FileNotFoundError("Supply the executable for RASPA 3.0.24.")
        identity["engine_sha256"]=sha256(Path(program).read_bytes()).hexdigest()
        engine=program
    if name in {"linker_profile","isotopes"}:
        from rdkit import rdBase
        identity["rdkit_version"]=rdBase.rdkitVersion
    if cache is None:
        return {"result":calculate(name,arguments,directory,engine),"evidence":files,"cache":"disabled"}
    result,receipt=obtain(Path(cache),identity,lambda:calculate(name,arguments,directory,engine))
    return {"result":result,"evidence":files,"cache":receipt["status"]}
