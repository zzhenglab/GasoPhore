"""Separate acquisition views from independent endpoints in a released, replayable benchmark."""
import random
from .pore_campaign import policy as registered_policy
from .dataset import data_directory, read_table


def _panel(campaign, panel, data):
    rows = [r for r in read_table(data,"acquisition-candidates.csv.gz") if r["campaign"]==campaign and r["panel"]==panel]
    if not rows:
        raise ValueError("Unknown campaign and panel.")
    return rows


def replay(campaign="mixed", panel="P1", start=1, policy="astra", data=None):
    """Replay purchases in their recorded order and independently rescore the fine-grid objective."""
    directory = data_directory(data)
    candidates = _panel(campaign,panel,directory)
    fine = {r["candidate"]:float(r["fine_fraction"]) for r in candidates if r["mesh_qualified"]=="True"}
    history = [r for r in read_table(directory,"acquisition-histories.csv.gz") if
               (r["campaign"],r["panel"],r["start"],r["policy"])==(campaign,panel,str(start),policy)]
    history.sort(key=lambda r:int(r["selection_number"]))
    chosen = [r["candidate"] for r in history]
    if len(chosen)!=10 or len(set(chosen))!=len(chosen):
        raise ValueError("Choose a recorded ten-purchase trajectory.")
    ranked = sorted(fine,key=fine.get,reverse=True)
    rows = []
    for n in range(2,len(chosen)+1):
        observed = [fine[i] for i in chosen[:n] if i in fine]
        best = max(observed,default=0.0)
        rows.append(dict(round=n-2,queried=n,last=chosen[n-1],best_validated=best,regret=fine[ranked[0]]-best,
                         top3_recovery=len(set(chosen[:n]).intersection(ranked[:3]))/3))
    return rows


def numerical_replay(campaign="mixed", panel="P1", start=1, policy="expected_improvement", data=None):
    """Run the registered geometry, diversity or expected-improvement comparator with the same starts and reveal each coarse purchase in sequence."""
    directory = data_directory(data)
    candidates = _panel(campaign,panel,directory)
    feature_names={"pld":"PLD_A","lcd":"LCD_A","pv":"pore_volume_cm3_g","density":"density_g_cm3","probeArea":"probe_area_m2_g"}
    features={r["candidate"]:{"x":{k:float(r[column]) for k,column in feature_names.items()}} for r in candidates}
    coarse={r["candidate"]:float(r["coarse_fraction"]) if r["coarse_fraction"] else None for r in candidates}
    histories=read_table(directory,"acquisition-histories.csv.gz")
    order=[r["candidate"] for r in histories if (r["campaign"],r["panel"],r["start"],r["policy"])==
           (campaign,panel,str(start),"astra") and int(r["selection_number"])<=2]
    approaches={"expected_improvement":"numerical","diversity":"diversity","geometry":"proxy"}
    if len(order)!=2 or policy not in {*approaches,"random"}:
        raise ValueError("Unknown start or acquisition policy.")
    rng=random.Random(start)
    for _ in range(8):
        choice=(rng.choice(sorted(set(features)-set(order))) if policy=="random"
                else registered_policy(features,{i:coarse[i] for i in order},approaches[policy]))
        order.append(choice)
    return order
