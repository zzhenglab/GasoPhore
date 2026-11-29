"""Equilibrium sulfide fractions and reference-state checks."""
import json
import math

def numeric(v):
    if type(v) not in (int,float) or not math.isfinite(v):
        raise ValueError("A finite number is required")
    return float(v)


def species_fractions(ph,pka1,pka2):
    powers=(0.,ph-pka1,2*ph-pka1-pka2)
    largest=max(powers)
    weights=[10.**(x-largest) for x in powers]
    total=math.fsum(weights)
    return dict(zip(("H2S_aq","HS_minus","S_2minus"),[v/total for v in weights]))


def speciation(request,basis):
    spec=json.loads(basis)
    if (spec.get("schema")!="aqueous-acid-base-reference/1" or spec.get("solute")!="H2S" or
        spec.get("medium")!="dilute_water" or not spec.get("source_doi") or not spec.get("source_locator")):
        raise ValueError("A source-located dilute-water sulfide reference is required")
    ph=numeric(request["pH"])
    pka1,pka2,t=(numeric(request[k]) for k in ("pKa1","pKa2","temperature_K"))
    if not (0<=ph<=14 and 0<pka1<pka2 and t>0 and t==numeric(spec["temperature_K"]) and
            (pka1,pka2)==(numeric(spec["pKa1"]),numeric(spec["pKa2"]))):
        raise ValueError("Specify pH in 0–14 and the constants and temperature of the bound dilute-water reference")
    result=dict(mole_fractions=species_fractions(ph,pka1,pka2),basis="dissolved H2S, HS- and S2- only",
                temperature_K=t,pH=ph,pKa1=pka1,pKa2=pka2,medium=spec["medium"],
                source_doi=spec["source_doi"],source_locator=spec["source_locator"],
                method="Diprotic acid mass action at fixed pH with ideal dilute-solution activity coefficients")
    if "comparison_pKa2_lower_bound" in spec:
        lower=numeric(spec["comparison_pKa2_lower_bound"])
        if lower<=pka1 or not spec.get("comparison_source_doi") or not spec.get("comparison_locator"):
            raise ValueError("A sourced second-ionization bound is required for the sensitivity calculation")
        bound=species_fractions(ph,pka1,lower)
        result["second_ionization_sensitivity"]=dict(pKa2_lower_bound=lower,S_2minus_fraction_upper_bound=bound["S_2minus"],
            condition="The first constant is held fixed while imposing the alternative lower bound on pKa2.",
            source_doi=spec["comparison_source_doi"],locator=spec["comparison_locator"])
    return result
