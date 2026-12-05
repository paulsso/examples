"""Execute each notebook with timing; dump text outputs and stderr, save images to scratch."""
import base64, sys, time
from pathlib import Path
import nbformat
from nbclient import NotebookClient
course = Path.home() / "Projects/examples-wt/quantum-mechanics/quantum-mechanics"
img = Path.home() / "scratch/qc/quantum-mechanics/notebooks-work/img"
img.mkdir(exist_ok=True)
sel = sys.argv[1:] or [p.name for p in sorted((course / "notebooks").glob("*.ipynb"))]
for name in sel:
    nb = nbformat.read(course / "notebooks" / name, as_version=4)
    t = time.time()
    NotebookClient(nb, timeout=120, resources={"metadata": {"path": str(course / "notebooks")}}).execute()
    print(f"=== {name}: {time.time() - t:.1f} s")
    from datetime import datetime
    for i, c in enumerate(nb.cells):
        ex = c.get("metadata", {}).get("execution", {})
        if "iopub.execute_input" in ex and "shell.execute_reply" in ex:
            d = (datetime.fromisoformat(ex["shell.execute_reply"].rstrip("Z")) - datetime.fromisoformat(ex["iopub.execute_input"].rstrip("Z"))).total_seconds()
            if d > 1: print(f"  cell {i}: {d:.1f} s")
    k = 0
    for i, c in enumerate(nb.cells):
        for o in c.get("outputs", []):
            if o.output_type == "stream":
                print(f"[{i} {o.name}]", o.text.rstrip())
            elif "image/png" in o.get("data", {}):
                k += 1
                (img / f"{name[:4]}-{i:02d}-{k}.png").write_bytes(base64.b64decode(o.data["image/png"]))
            elif "text/plain" in o.get("data", {}):
                print(f"[{i} result]", o.data["text/plain"][:200])
