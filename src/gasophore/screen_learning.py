"""Estimate the out-of-source predictive contribution of intrinsic crystal descriptors."""
import json
from collections import Counter

import numpy as np
from scipy.stats import spearmanr
from sklearn.ensemble import ExtraTreesRegressor
from sklearn.model_selection import GroupKFold

# Inputs are intrinsic, independently computed properties. The allowlist excludes
# calculated loadings, job status, precision, identity, and outcome-derived descriptors.
BLOCKS = {
    "pore_dimensions": ("pld", "lcd"),
    "pore_volume_density": ("pv", "density"),
    "surface_area": ("probeArea",),
    "charge_magnitude": ("charge",),
    "pore_wall_composition": ("wallN15", "wallO15"),
}
SEED = 68371
FOLDS = 5
TREES = 80


def summarize_screen(raw):
    data = json.loads(raw)
    rows = data["rows"]
    if data.get("scope") != "admitted_research" or data.get("unit") != "mmol/g":
        raise ValueError("Require admitted pure-component uptake records in mmol/g")
    if len({r["crystal"] for r in rows}) != len(rows):
        raise ValueError("Resolve duplicate preparations before training")
    fields = [key for keys in BLOCKS.values() for key in keys]
    ids = {k: i for i, k in enumerate(fields)}
    x = np.array([[np.nan if r["x"][k] is None else float(r["x"][k]) for k in fields] for r in rows])
    y = np.asarray([float(r["q"]) for r in rows])
    groups = np.asarray([r["group"] for r in rows])
    if len(set(groups)) < 2 * FOLDS or len(y) < 30 or any(not g for g in groups):
        raise ValueError("Insufficient independent groups and preparations for five-fold evaluation")
    if not np.isfinite(y).all() or (y < 0).any() or np.isinf(x).any() or not np.ptp(y):
        raise ValueError("Invalid or constant response or infinite descriptor")
    folds = list(GroupKFold(FOLDS, shuffle=True, random_state=SEED).split(x, y, groups))
    blocks = {k: [ids[f] for f in v] for k, v in BLOCKS.items()}
    geometric = blocks["pore_dimensions"] + blocks["pore_volume_density"] + blocks["surface_area"]
    predictions = {k: np.zeros(len(y)) for k in ("training_median", "geometry", "all_descriptors")}
    losses = {key: np.zeros(len(y)) for key in blocks}
    fold_delta = {key: [] for key in blocks}
    freq = Counter(groups)
    wt = np.asarray([1 / freq[g] for g in groups])
    for i, (train, test) in enumerate(folds):
        if set(groups[train]) & set(groups[test]):
            raise ValueError("Leakage group shared between fit and evaluation")
        # Fit every preprocessing statistic within the training fold. Empty
        # training columns become constants. No test-set missingness indicators.
        med = np.array([np.median(col[np.isfinite(col)]) if np.isfinite(col).any() else 0.
                        for col in x[train].T])
        a, b = (np.where(np.isnan(x[indices]), med, x[indices]) for indices in (train, test))
        target = np.log1p(y[train] / .01)
        order = np.argsort(y[train])
        ws = wt[train][order].cumsum()
        predictions["training_median"][test] = y[train][order[np.searchsorted(ws, ws[-1] / 2)]]
        for name, cols in (("geometry", geometric), ("all_descriptors", list(range(len(fields))))):
            model = ExtraTreesRegressor(n_estimators=TREES, min_samples_leaf=4, n_jobs=1, random_state=SEED+i)
            model.fit(a[:, cols], target, sample_weight=wt[train])
            predictions[name][test] = np.expm1(model.predict(b[:, cols])) * .01
        base = np.abs(y[test] - predictions["all_descriptors"][test])
        rng = np.random.default_rng(SEED + i)
        for key, cols in blocks.items():
            shuffled_error = np.zeros(len(test))
            for _ in range(8):
                perturbed = b.copy()
                order = rng.permutation(len(test))
                perturbed[:, cols] = b[order][:, cols]
                shuffled_error += np.abs(y[test] - .01 * np.expm1(model.predict(perturbed))) / 8
            losses[key][test] = shuffled_error - base
            fold_delta[key].append(float(np.average(shuffled_error-base, weights=wt[test])))
    labels, group_ix = np.unique(groups, return_inverse=True)
    sizes = np.bincount(group_ix)
    draws = np.random.default_rng(SEED).integers(len(labels), size=(1200, len(labels)))
    def interval(delta):
        source_means = np.bincount(group_ix, weights=delta) / sizes
        lo, hi = np.quantile(source_means[draws].mean(axis=1), [.025, .975])
        return {"estimate": float(source_means.mean()), "group_bootstrap_95": [float(lo), float(hi)]}
    errors = {k: np.abs(y - v) for k, v in predictions.items()}
    importance = {key: {**interval(v), "positive_folds": sum(t > 0 for t in fold_delta[key])}
                  for key, v in losses.items()}
    gain = interval(errors["training_median"] - errors["all_descriptors"])
    supported = sorted((key for key, v in importance.items()
                        if gain["group_bootstrap_95"][0] > 0 and v["group_bootstrap_95"][0] > 0
                        and v["positive_folds"] >= 4), key=lambda k: -importance[k]["estimate"])
    claim = {"kind": "retrospective_predictive_association", "condition": data["condition"],
             "supported_descriptor_blocks": supported, "baseline_gain": gain,
             "next_test": ("Independently measure matched crystals varying " + supported[0] +
                           " while matching the remaining intrinsic descriptors. Register the contrast before measuring."
                           if supported else "Collect independent measurements before assigning a descriptor priority."),
             "decision_actor": "prespecified numerical interpretation rule"}
    return {
        "condition": data["condition"], "structures": len(y), "independent_groups": len(labels),
        "folds": FOLDS, "seed": SEED, "trees_per_fit": TREES, "mae_unit": "mmol/g",
        "held_out": {name: {"mae": float(np.average(e, weights=wt)),
                            "spearman_rho": (float(spearmanr(y, predictions[name]).statistic)
                                             if np.ptp(predictions[name]) else None)}
                     for name,e in errors.items()},
        "chemistry_gain_over_geometry": interval(errors["geometry"] - errors["all_descriptors"]),
        "block_permutation": importance, "knowledge": claim,
        "descriptor_missing_counts": {key: int(np.isnan(x[:, i]).sum()) for i,key in enumerate(fields)},
        "interpretation": "Positive permutation loss measures predictive dependence on a descriptor block. Paired intervals resample held-out source groups conditional on the fitted folds. Correlated descriptors can share predictive information. A matched independent material contrast is required to test a mechanism.",
    }
