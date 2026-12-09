"""V1b fixtures: per-history information and score from the source study's analitico/fim_m3.py.

Usage: python3 -I make_fixtures_v1b.py <path to source repository> <output json>
Writes 25 simulated histories (5 schemes x 5) with the information matrix and score that fim_m3.py computes
at three parameter points, so the R port can be checked to 1e-10.
"""
import json, sys
sys.path.insert(0, sys.argv[1] + "/analitico")
sys.path.insert(0, sys.argv[1])
import numpy as np
import fim_m3 as F

rng = np.random.default_rng(20261209)
points = [(-0.5, 1.0, 0.5), (-1.5, 1.5, 0.25), (0.5, 0.5, 1.0)]
out = []
for scheme, T in [("fixed", 60), ("jitter", 60), ("random", 60), ("twolag", 40), ("eventcont", 40)]:
    for i in range(5):
        h = F.simulate_history(rng, scheme, T)
        for (b, a, d) in points:
            info, score, _ = F.person_info(np.asarray(h["time"]), np.asarray(h["y"]), np.asarray(h["mark"]), b, a, d)
            out.append(dict(scheme=scheme, i=i, beta=b, alpha=a, delta=d,
                            time=np.asarray(h["time"]).tolist(), y=[int(v) for v in h["y"]], mark=[int(v) for v in h["mark"]],
                            info=np.asarray(info).tolist(), score=np.asarray(score).tolist()))
json.dump(out, open(sys.argv[2], "w"))
print(len(out), "fixtures")
