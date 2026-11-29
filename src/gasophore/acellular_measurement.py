"""Equilibrium accounting for a volatile analyte in a closed acellular measurement."""
import json
import math

from scipy.optimize import brentq

GAS_CONSTANT = 8.31446261815324  # J mol^-1 K^-1


def finite(value, name, *, positive=False):
    if type(value) not in (int, float) or not math.isfinite(value):
        raise ValueError(f"{name} must be finite")
    if value < 0 or (positive and value == 0):
        raise ValueError(f"Invalid {name}")
    return float(value)


def aqueous_neutral_fraction(pH, acid):
    if not acid:
        if pH is not None:
            raise ValueError("pH is only interpreted through a declared acid dissociation model")
        return 1.0, [1.0]
    if not acid.get("source") or not acid.get("locator") or not acid.get("pKa"):
        raise ValueError("Supply the acid dissociation values and their source")
    pka=acid["pKa"]
    if type(pH) not in (float,int) or not math.isfinite(pH) or not -2<=pH<=16:
        raise ValueError("Supply the fixed solution pH")
    if not 1<=len(pka)<=4 or any(type(p) not in (float,int) or not math.isfinite(p) or not -10<=p<=25 for p in pka):
        raise ValueError("Invalid acid dissociation constants")
    if any(p>=q for p,q in zip(pka,pka[1:])):
        raise ValueError("Consecutive pKa values must increase")
    log_weights=[0.]
    for p in pka:
        log_weights.append(log_weights[-1]+pH-p)
    largest=max(log_weights)
    weights=[10**(x-largest) for x in log_weights]
    denominator=math.fsum(weights)
    return weights[0]/denominator,[w/denominator for w in weights]


def occupancy(concentration,Kd):
    if concentration<=Kd:
        ratio=concentration/Kd
        return ratio/(1.+ratio)
    return 1./(1.+Kd/concentration)


def equilibrate(protocol_bytes,reference_bytes):
    """Return bulk phase amounts from an identified neutral species and a calibration budget.

    Henry's constant converts neutral dissolved concentration to partial pressure.
    Acid equilibria apply only to unbound dissolved solute. Each receptor is a
    distinct population of equivalent sites binding the neutral dissolved form.
    """
    p,r=map(json.loads,(protocol_bytes,reference_bytes))
    if r.get("schema")=="closed-acellular-library/1":
        if p.get("species") not in r.get("species_references",{}):
            raise ValueError("No reference for this analyte")
        r=r["species_references"][p["species"]]
    if p.get("schema")!="closed-acellular-protocol/1" or r.get("schema")!="closed-acellular-reference/1":
        raise ValueError("Unknown input contract")
    if not p.get("species") or p["species"]!=r.get("species") or not p.get("basis"):
        raise ValueError("A matched analyte and specimen or scenario basis are required")
    temp=finite(p["temperature_K"],"temperature",positive=True)
    if temp!=r["temperature_K"]:
        raise ValueError("The partition and acid reference must match the protocol temperature")
    liquid=finite(p["liquid_mL"],"liquid volume",positive=True)
    head=finite(p["headspace_mL"],"headspace volume")
    total=finite(p["total_nmol"],"analyte amount")
    hf=r["henry"]
    if hf.get("unit")!="mol m-3 Pa-1" or not hf.get("source") or not hf.get("medium"):
        raise ValueError("Specify a concentration-per-pressure Henry coefficient with a source and medium")
    hcp=finite(hf["value"],"Henry coefficient",positive=True)
    alpha,aq_fractions=aqueous_neutral_fraction(p.get("pH"),r.get("acid"))
    partition=hcp*GAS_CONSTANT*temp
    capacity=liquid/alpha+head/partition  # nmol per uM of neutral dissolved species
    catalog=r.get("binding_reference",{})
    site_amounts={}
    for name,concentration in p.get("site_totals_uM",{}).items():
        if name not in catalog or not catalog[name].get("source") or not catalog[name].get("observable"):
            raise ValueError("A declared binding population requires a source-linked dissociation constant")
        kd=finite(catalog[name]["Kd_uM"],"dissociation constant",positive=True)
        site_amounts[name]=(liquid*finite(concentration,"total sites"),kd)
    cmax=total/capacity
    if not math.isfinite(capacity) or not math.isfinite(cmax):
        raise ValueError("Protocol exceeds the numerical range")
    def residual(x):
        bound=math.fsum(n*occupancy(cmax*x,k) for n,k in site_amounts.values())
        return x+bound/total-1.
    if total==0:
        neutral=0.
    elif not any(n for n,_ in site_amounts.values()):
        neutral=cmax
    else:
        neutral=cmax*brentq(residual,0.,1.,xtol=5e-324,maxiter=2048)
    aq_total=liquid*neutral/alpha
    amounts={"neutral_aqueous_nmol":liquid*neutral,"ionized_aqueous_nmol":aq_total*(1.-alpha),
             "gas_nmol":head*neutral/partition}
    bound={k:{"bound_nmol":n*occupancy(neutral,kd),"fraction_sites_occupied":occupancy(neutral,kd)}
           for k,(n,kd) in site_amounts.items()}
    error=math.fsum([*amounts.values(),*[v["bound_nmol"] for v in bound.values()]])-total
    if abs(error)>1e-10*max(total,1e-20):
        raise ValueError("Closed-system analyte balance failed")
    return {"model":"closed-acellular-equilibrium/1","species":p["species"],"basis":p["basis"],"total_nmol":total,
            "liquid_mL":liquid,"headspace_mL":head,"temperature_K":temp,"neutral_free_uM":neutral,
            "all_unbound_dissolved_uM":neutral/alpha,"partial_pressure_Pa":neutral*1.e-3/hcp if head else None,
            "aqueous_species_fractions":aq_fractions,"phase_amounts":amounts,"bound_populations":bound,
            "balance_residual_nmol":error,"liquid_gas_neutral_concentration_ratio":partition,
            "scope":"Closed ideal-gas headspace and dilute water partition with fixed pH and independent reversible sites. Equilibrium quantities; sample-specific release and transport rates require separate measurements."}
