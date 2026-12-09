"""Write the submission file HFB6.JSON from a run's JSON, completing the metadata the
HFB6 description (Sec. 5.2) asks for.  usage:
    finalize_submission.py run.json fe_precompute.log out/HFB6.JSON [git_commit]

* wall_time_s: the FE precompute of the layering correction is problem specific (layer
  moduli, mesh), so it is counted as numerical initialisation and added to the run time.
* code_availability "other" is explained in comments, as Sec. 5.2.1 requires.
* mesh_size_*: fracture-plane cell size; the FE mesh is defined in comments.
"""
import json
import re
import sys

src, felog, out = sys.argv[1:4]
commit = sys.argv[4] if len(sys.argv) > 4 else None
d = json.load(open(src))
m = d["metadata"]
fe_s = sum(float(x) for x in re.findall(r"done ([0-9.]+) s", open(felog).read()))
run_s = float(m["wall_time_s"])
m["wall_time_s"] = round(run_s + fe_s, 1)
m["hardware"] = "Intel Xeon processor @ 2.30 GHz, 4 vCPUs (cloud container), 16 GB RAM; no GPU"
if commit:
    m["git_commit"] = commit
c = m["comments"]
c = re.sub(r"wall_time_s excludes the one-off FE precompute.*?\)\. ", "", c)
c += (f" wall_time_s = FE precompute of the layering correction ({fe_s:.0f} s, 4 cores) + coupled simulation "
      f"({run_s:.0f} s). mesh_size_min_m/max_m are the fracture-plane cell size; the FE model of the layering "
      "correction uses elements of half that size at the fracture plane, graded (ratio 1.3) to a clamped "
      "boundary at 1 km. code_availability 'other': self-written research code (Python), not yet publicly "
      "released.")
m["comments"] = c
json.dump(d, open(out, "w"))
print(f"wrote {out}: wall_time_s {m['wall_time_s']} (run {run_s} + FE {fe_s:.1f})")
