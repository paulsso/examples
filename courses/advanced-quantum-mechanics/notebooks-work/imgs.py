"""Dump the PNG figures of an executed notebook to out/img/<name>-<cell>.png."""
import base64, json, sys, pathlib
p = pathlib.Path(sys.argv[1]); nb = json.load(open(p))
d = p.parent / "img"; d.mkdir(exist_ok=True)
for i, c in enumerate(nb["cells"]):
    for j, o in enumerate(c.get("outputs", [])):
        if "image/png" in o.get("data", {}):
            f = d / f"{p.stem}-{i:02d}{j}.png"; f.write_bytes(base64.b64decode(o["data"]["image/png"])); print(f)
