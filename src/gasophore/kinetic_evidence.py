"""Audit first-order time scales reported for identified biochemical observables."""
import math


SECONDS = {"ns": 1e-9, "us": 1e-6, "ms": 1e-3, "s": 1.0, "min": 60.0}


def positive(value):
    if type(value) not in (float, int) or not math.isfinite(value) or value <= 0:
        raise ValueError("A measurement must be a finite positive number")
    return value


def compare_timescales(table):
    """Retain each assay's specimen and observable when converting a decay time scale."""
    if not isinstance(table, dict) or table.get("schema") != "first-order-assays/1":
        raise ValueError("Supply a first-order-assays/1 evidence table")
    if not isinstance(table.get("observations"), list) or not table["observations"]:
        raise ValueError("Supply at least one observed kinetic phase")
    results = []
    seen = set()
    for row in table["observations"]:
        meta = ("id", "specimen", "observable", "condition", "source", "locator")
        if not isinstance(row, dict) or any(not isinstance(row.get(k), str) or not row[k].strip() for k in meta):
            raise ValueError("Each measured phase requires a specimen, condition and source locator")
        if row["id"] in seen or row.get("model") != "single_exponential":
            raise ValueError("Use a distinct ID for each explicitly identified exponential phase")
        seen.add(row["id"])
        value = positive(row["value"])
        unit = row["unit"]
        kind = row["quantity"]
        if kind == "rate" and unit in {"1/" + s for s in SECONDS}:
            rate = value / SECONDS[unit[2:]]
        elif kind == "half_time" and unit in SECONDS:
            rate = math.log(2) / (value * SECONDS[unit])
        else:
            raise ValueError("Expected a first-order rate or a half-time with compatible units")
        positive(rate)
        half = positive(math.log(2) / rate)
        result = {k: row[k] for k in meta}
        result.update(rate_per_s=rate, half_time_s=half, reported_quantity=kind)
        if "plus_minus" in row:
            error = positive(row["plus_minus"])
            if error >= value:
                raise ValueError("The supplied uncertainty includes a nonpositive measurement")
            if kind == "rate":
                interval = [math.log(2)*SECONDS[unit[2:]]/v for v in (value+error, value-error)]
            else:
                interval = [(value-error)*SECONDS[unit], (value+error)*SECONDS[unit]]
            result["half_time_range_from_reported_error_s"] = interval
        if "reported_half_time" in row:
            check = row["reported_half_time"]
            if kind != "rate" or check["unit"] not in SECONDS:
                raise ValueError("A paired reporting check requires a separately printed half-time and a rate")
            factor = SECONDS[check["unit"]]
            printed = positive(check["value"])*factor
            tolerance = positive(check["rounding_step"])*factor/2
            result["paired_reporting_check"] = {
                "reported_s": printed, "absolute_difference_s": abs(half-printed),
                "within_printed_half_time_precision": abs(half-printed) <= tolerance,
            }
        results.append(result)
    return {"observations": results, "model": "single exponential for the specified kinetic phase"}
