"""Print the text outputs of an executed notebook and save its images as PNGs."""
import base64
import sys
from pathlib import Path

import nbformat

for path in sys.argv[1:]:
    nb = nbformat.read(path, as_version=4)
    stem = Path(path).stem
    img = 0
    for i, c in enumerate(nb.cells):
        if c.cell_type != "code":
            continue
        for o in c.get("outputs", []):
            if o.output_type == "stream":
                print(f"[{i}] {o.text.rstrip()}")
            elif o.output_type == "error":
                print(f"[{i}] ERROR {o.ename}: {o.evalue}")
            elif "data" in o:
                if "image/png" in o.data:
                    img += 1
                    p = Path(path).parent / f"{stem}-{img}.png"
                    p.write_bytes(base64.b64decode(o.data["image/png"]))
                    print(f"[{i}] image -> {p}")
                elif "text/plain" in o.data:
                    print(f"[{i}] {o.data['text/plain']}")
