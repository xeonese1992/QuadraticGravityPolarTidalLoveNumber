"""Recheck a completed point with the retained archived KI reference chart.

Usage: python validation/recheck_saved_point.py /absolute/path/to/point_directory
This verifies saved states without repeating the expensive BVP integration.
"""
import csv,json,sys
from pathlib import Path
from decimal import Decimal,getcontext
root=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(root))
import numerics
directory=Path(sys.argv[1]).resolve()
op=numerics.import_operators(directory);q=op.q;mp=q.mp
mp.mp.dps=90;getcontext().prec=100
q.metadata=json.loads((directory/"background_metadata.json").read_text())
q.records=list(csv.DictReader((directory/"background.csv").open()))
q.bg.RH=Decimal(q.metadata["horizon_radius"])
import solve_matching as sol
sol.ANORM=mp.mpf(q.metadata["A_infinity_estimate"])
sol.lc.RADII=[mp.mpf(z["r"]) for z in q.records];sol.lc.series.cache_clear()
import verify_and_reconstruct as vr
matches=[json.loads(p.read_text()) for p in (directory/"results").glob("matched_*.json")]
final=max(matches,key=lambda d:mp.mpf(d["outer_radius"]))
rec=min(final["physical_records"],key=lambda z:abs(mp.mpf(z["r"])-3*mp.mpf(str(q.bg.RH))))
out=vr.reconstruct_at(mp.mpf(rec["r"]),mp.matrix(rec["state"]))
print(json.dumps({"KI_reference_mass_internal":str(q.MREF),"r":rec["r"],
                  "checks":out["original_equation_checks"]},indent=2))
assert mp.mpf(out["original_equation_checks"]["maximum_normalized"])<mp.mpf("1e-24")
