import json, sys
from pathlib import Path

# Usage: python3 check_global_outputs.py [folder with the three global outputs; default ../outputs]
d = Path(sys.argv[1] if len(sys.argv) > 1 else "../outputs")
def load(name):
    return json.loads((d / name).read_text())
q=load("global_exterior_cover.json")
f=load("global_lower_bound_and_tails.json")
s=load("global_witness_region.json")
assert q["stats"] == {"tested":1184,"passed":662,"local":14,"unresolved":0}
assert q["remaining"] == [] and q["block"] == [2800,2880,7640,7720]
assert int(q["worst"]) < int(q["target"]) <= int(f["target"][1])
assert int(f["rhoTail"][1]) < int(q["target"])
assert int(f["tTail"][1]) < int(q["target"])
assert int(f["LB"][0]) > 571578000000000000
assert int(s["dv0"][1]) < 0 < int(s["dv03"][0])
assert int(s["overlapWeight"][1]) < int(s["p2lower"][0])
print("Exterior, analytic tails, admissibility, and feasible benchmark all pass.")
