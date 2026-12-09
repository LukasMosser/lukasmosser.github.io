"""Run the ARMA checker notebook on a result JSON and dump its text output and
figures.  usage: run_checker.py result.json outdir"""
import sys, json, shutil, base64, os, subprocess
REPO = "/tmp/claude-0/s/633757150622/scratchpad/arma/repo"
src, outdir = sys.argv[1], sys.argv[2]
os.makedirs(outdir, exist_ok=True)
os.makedirs(f"{REPO}/submission/json", exist_ok=True)
shutil.copy(src, f"{REPO}/submission/json/HFB6.json")
nb = json.load(open(f"{REPO}/notebooks/check_hf_submission.ipynb"))
for c in nb["cells"]:
    if c["cell_type"] == "code":
        s = "".join(c["source"])
        if 'BENCHMARK = "HFB1a"' in s:
            c["source"] = s.replace('BENCHMARK = "HFB1a"', 'BENCHMARK = "HFB6"')
tmp = f"{REPO}/notebooks/_checker_in.ipynb"
json.dump(nb, open(tmp, "w"))
subprocess.run(["/home/user/venv/bin/jupyter", "nbconvert", "--to", "notebook", "--execute",
                "--ExecutePreprocessor.timeout=600",
                "--output-dir", os.path.abspath(outdir), "--output", "checker_out.ipynb", tmp], check=True)
out = json.load(open(f"{outdir}/checker_out.ipynb"))
k = 0
with open(f"{outdir}/checker_log.txt", "w") as log:
    for c in out["cells"]:
        for o in c.get("outputs", []):
            if "text" in o:
                log.write("".join(o["text"]))
            d = o.get("data", {})
            if "text/plain" in d and "image/png" not in d:
                log.write("".join(d["text/plain"]) + "\n")
            if "image/png" in d:
                open(f"{outdir}/fig{k:02d}.png", "wb").write(base64.b64decode(d["image/png"]))
                k += 1
print(open(f"{outdir}/checker_log.txt").read())
print(k, "figures written to", outdir)
