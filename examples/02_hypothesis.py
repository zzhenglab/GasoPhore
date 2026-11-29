"""Evaluate the preregistered NO versus CO difference using two independent repeat seeds."""
from gasophore.instruments import run_skill

out=run_skill("contrast_test",{})["result"]
print(out["material_id"],"registered minimum difference",out["margin_mmol_g"],"mmol/g")
for row in out["independent_repeats"]:
    print("Seed",row["seed"],"observed difference",round(row["difference_mmol_g"],4),"mmol/g")
print("Both conservative envelopes exceed the margin:",out["supported_on_both"])
