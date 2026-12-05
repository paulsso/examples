"""Print the text outputs and errors of an executed notebook; count images."""
import json, sys
nb = json.load(open(sys.argv[1]))
for i, c in enumerate(nb["cells"]):
    if c["cell_type"] != "code":
        continue
    imgs = 0
    for o in c.get("outputs", []):
        if o["output_type"] == "stream":
            print("".join(o["text"]).rstrip())
        elif o["output_type"] == "error":
            print("ERROR", o["ename"], o["evalue"])
        elif "image/png" in o.get("data", {}):
            imgs += 1
    if imgs:
        print(f"  [cell {i}: {imgs} figure(s)]")
