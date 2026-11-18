import sys, json, base64, os
nb = json.load(open(sys.argv[1], encoding="utf-8"))
outdir = sys.argv[2]
n = 0
for i, c in enumerate(nb["cells"]):
    if c["cell_type"] != "code":
        continue
    for o in c.get("outputs", []):
        if o["output_type"] == "stream":
            print(f"--- cell {i} [{o['name']}]\n" + "".join(o["text"])[:6000])
        elif o["output_type"] in ("execute_result", "display_data"):
            d = o["data"]
            if "image/png" in d:
                n += 1
                p = os.path.join(outdir, f"fig{n}_cell{i}.png")
                open(p, "wb").write(base64.b64decode(d["image/png"]))
                print(f"--- cell {i} image -> {p}")
            elif "text/plain" in d:
                print(f"--- cell {i} [result]\n" + "".join(d["text/plain"])[:4000])
        elif o["output_type"] == "error":
            print(f"--- cell {i} ERROR", o["ename"], o["evalue"])
