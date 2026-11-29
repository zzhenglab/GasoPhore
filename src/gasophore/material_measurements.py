"""Scientific operations on supplied, policy-visible measurement records."""
from bisect import bisect_left
from math import isclose, isfinite, sqrt
from unicodedata import normalize


def normalized(value):
    return normalize("NFKC", str(value)).strip().casefold()


def literature_rows(rows, filters):
    """Query a supplied collection by chemical identity, endpoint and source locator."""
    fields = {"gas", "doi", "endpoint_type", "specimen_label"}
    if not filters or set(filters) - fields or any(not normalized(v) for v in filters.values()):
        raise ValueError("Supply a gas, DOI, endpoint type or specimen filter")
    selected = []
    for row in rows:
        if not fields.union({"source_url", "locator"}).issubset(row):
            raise ValueError("An evidence row lacks an identity or source column")
        matches = all(normalized(value) in normalized(row[key]) if key == "specimen_label"
                      else normalized(value) == normalized(row[key]) for key, value in filters.items())
        if matches:
            selected.append(dict(row))
    return {"matches":selected, "count":len(selected),
            "scope":"Matches in the supplied register. Specimen text matches need independent batch resolution."}


def number(value):
    if isinstance(value, bool) or not isfinite(float(value)):
        raise ValueError("Expected a finite numerical measurement")
    return float(value)


def bracket(points, position):
    x = [p[0] for p in points]
    i = bisect_left(x, position)
    if i < len(x) and x[i] == position:
        return {"value":points[i][1], "method":"reported", "bracket":[x[i], x[i]]}
    if i == 0 or i == len(x):
        raise ValueError("Requested endpoint is outside the measured pressure or angular range")
    left, right = points[i-1], points[i]
    value = left[1] + (right[1]-left[1]) * (position-left[0]) / (right[0]-left[0])
    return {"value":value, "method":"linear interpolation", "bracket":[left[0],right[0]]}


def pressure_window_bar(window):
    if not isinstance(window, (list, tuple)) or len(window) != 2:
        raise ValueError("Supply two endpoint pressures in bar")
    low, high = map(number, window)
    if not 0 <= low < high:
        raise ValueError("Use nonnegative ordered endpoint pressures in bar")
    return low, high


def gas_label(value):
    name = normalized(value)
    aliases = {"co": "carbon monoxide", "no": "nitric oxide", "h2s": "hydrogen sulfide"}
    return aliases.get(name, name)


def sorption_analysis(data, window, *, record_id=None, select=None):
    """Resolve one pure-gas curve by exact record ID or material, gas and temperature."""
    low, high = pressure_window_bar(window)
    if (record_id is None) == (select is None):
        raise ValueError("Supply exactly one of record or select for sorption analysis")
    if isinstance(data, dict):
        data = [data]
    if not isinstance(data, list):
        raise ValueError("Supply an isotherm record or an array of isotherm records")
    records = []
    for entry in data:
        record = entry.get("isotherm", entry) if isinstance(entry, dict) else None
        if not isinstance(record, dict):
            raise ValueError("Expected an isotherm object")
        records.append(record)
    if record_id is not None:
        if not isinstance(record_id, str) or not record_id.strip():
            raise ValueError("Supply a nonempty isotherm record identifier")
        matches = [record for record in records if record.get("filename") == record_id]
        if len(matches) != 1:
            raise ValueError("Expected one matching isotherm identifier")
        return sorption_window(matches[0], low, high)

    if not isinstance(select, dict) or set(select) != {"material", "gas", "temperature_K"}:
        raise ValueError("select requires material, gas and temperature_K")
    if not all(isinstance(select[key], str) and select[key].strip() for key in ("material", "gas")):
        raise ValueError("Use nonempty material and gas names in select")
    if not isinstance(select["temperature_K"], (int, float)):
        raise ValueError("Use a numerical temperature in kelvin")
    temperature = number(select["temperature_K"])
    if temperature <= 0:
        raise ValueError("Supply a positive temperature in kelvin")
    material = normalized(select["material"])
    gas = gas_label(select["gas"])
    matches = []
    for record in records:
        host = record.get("adsorbent")
        guests = record.get("adsorbates")
        if not isinstance(host, dict) or not isinstance(host.get("name"), str) or not isinstance(guests, list):
            raise ValueError("Each curve needs an adsorbent name and adsorbate list for material selection")
        if normalized(host["name"]) != material or len(guests) != 1:
            continue
        guest = guests[0]
        if not isinstance(guest, dict) or not isinstance(guest.get("name"), str):
            raise ValueError("The selected material has an unidentified guest")
        if gas not in (gas_label(guest["name"]), normalized(guest.get("InChIKey", ""))):
            continue
        if number(record["temperature"]) != temperature:
            continue
        if not isinstance(record.get("filename"), str) or not record["filename"].strip():
            raise ValueError("A matching isotherm lacks a source record identifier")
        matches.append(record)
    if len(matches) == 1:
        return sorption_window(matches[0], low, high)
    candidates = [
        {"record": item["filename"], "doi": item["DOI"], "material": item["adsorbent"]["name"],
         "gas": item["adsorbates"][0]["name"], "temperature_K": number(item["temperature"]),
         "branch": item.get("branch") or "unreported"}
        for item in matches
    ]
    return {"status": "ambiguous" if matches else "no_match", "candidates": candidates,
            "count": len(matches), "selection": dict(select)}


def sorption_window(record, low, high):
    """Measure an inventory difference within one supplied pure-gas ISODB isotherm."""
    pressure_scale = {"bar":1.0, "kpa":0.01, "pa":0.00001, "mpa":10.0}
    p_scale = pressure_scale.get(normalized(record["pressureUnits"]))
    if p_scale is None or normalized(record["adsorptionUnits"]) not in {"mmol/g", "mol/kg"}:
        raise ValueError("Use a declared absolute pressure unit and mmol/g or mol/kg uptake")
    low, high = pressure_window_bar((low, high))
    temperature = number(record["temperature"])
    if temperature <= 0 or len(record["adsorbates"]) != 1:
        raise ValueError("Require a positive temperature and a pure gas")
    guest = record["adsorbates"][0]
    points = []
    for row in record["isotherm_data"]:
        species = row["species_data"]
        if (len(species) != 1 or number(species[0]["composition"]) != 1 or
                not guest.get("InChIKey") or species[0]["InChIKey"] != guest["InChIKey"]):
            raise ValueError("Mixed or unidentified gas in the measured trace")
        p = number(row["pressure"]) * p_scale
        q = number(row["total_adsorption"])
        if p < 0 or not isclose(q, number(species[0]["adsorption"]), rel_tol=1e-5, abs_tol=1e-8):
            raise ValueError("Invalid pressure or inconsistent species and total loading")
        points.append((p,q))
    if len(points) < 2:
        raise ValueError("Need at least two points on one reported branch")
    if points[0][0] > points[-1][0]:
        points.reverse()
    if any(right[0] <= left[0] for left,right in zip(points,points[1:])):
        raise ValueError("Resolve repeated pressures and mixed branches before interpolation")
    first, last = bracket(points,low), bracket(points,high)
    return {"doi":record["DOI"], "record":record["filename"], "specimen":record["adsorbent"]["name"],
            "gas":guest["name"], "temperature_K":temperature, "branch":record.get("branch") or "unreported",
            "pressure_range_bar":[points[0][0],points[-1][0]], "requested_bar":[low,high],
            "low_mmol_g":first, "high_mmol_g":last, "inventory_difference_mmol_g":last["value"]-first["value"],
            "scope":"Single digitized curve. An equilibrium inventory difference does not measure time-dependent release."}


def powder_comparison(first, second, interval):
    """Cosine of two piecewise-linear PXRD curves integrated on a common 2θ interval."""
    def profile(item):
        if not str(item["specimen"]).strip() or not str(item["source"]).strip():
            raise ValueError("Identify the specimen and source of each powder profile")
        if len(item["two_theta_deg"]) != len(item["intensity"]):
            raise ValueError("Angle and intensity vectors have different lengths")
        pts = [(number(a),number(i)) for a,i in zip(item["two_theta_deg"],item["intensity"])]
        if len(pts) < 2 or any(b[0] <= a[0] for a,b in zip(pts,pts[1:])):
            raise ValueError("Supply a strictly increasing angular axis")
        return pts
    wavelengths = [number(v["wavelength_A"]) for v in (first,second)]
    if min(wavelengths) <= 0 or not isclose(*wavelengths, rel_tol=1e-6):
        raise ValueError("Match wavelengths before comparing profiles in two theta")
    low,high = map(number, interval)
    if not 0 <= low < high <= 180:
        raise ValueError("Use a physical, ordered angular interval")
    a,b = profile(first),profile(second)
    if max(a[0][0],b[0][0]) > low or min(a[-1][0],b[-1][0]) < high:
        raise ValueError("The requested interval must be measured by both profiles")
    import numpy as np
    grid = np.array(sorted({low,high}.union(x for x,y in a+b if low<x<high)))
    def interpolate(pts):
        x,y = zip(*pts)
        return np.interp(grid,x,y)
    def inner(x,y):
        # Exact integral of a product of two linear functions over each common segment.
        return float((np.diff(grid)*(2*x[:-1]*y[:-1]+x[:-1]*y[1:]+x[1:]*y[:-1]+2*x[1:]*y[1:])).sum()/6)
    x,y = interpolate(a),interpolate(b)
    norm = sqrt(inner(x,x)*inner(y,y))
    if not norm > 0:
        raise ValueError("Profile has zero intensity over the comparison interval")
    return {"specimens":[v["specimen"] for v in (first,second)], "sources":[v["source"] for v in (first,second)],
            "wavelength_A":wavelengths[0], "two_theta_deg":[low, high], "integration_knots":len(grid),
            "cosine":max(-1.,min(1.,inner(x,y)/norm)),
            "scope":"Unshifted profiles as supplied. Texture, background, broadening and phase mixtures can affect agreement."}
