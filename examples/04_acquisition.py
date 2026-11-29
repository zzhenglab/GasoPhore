"""Recompute independent scores from archived decisions, then run descriptor-based acquisition."""
from gasophore.evaluation import numerical_replay,replay

for campaign in ("mixed","MOF","COF"):
    rows=replay(campaign=campaign,panel="P1",start=1,policy="astra")
    print(campaign,"archived agent, top-three recovery by round:",
          " ".join(f"{r['top3_recovery']:.2f}" for r in rows))
    for method in ("expected_improvement","diversity","random"):
        print(method,"matched-start acquisition:",", ".join(numerical_replay(campaign=campaign,policy=method)))
