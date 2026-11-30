import os, re, statistics as st
BS = chr(92)
LONG = BS + BS + "?" + BS          # Windows long-path prefix
root = os.path.abspath(r"test\speltoides_20gene_test\04_divergence\codeml_inputs")
rows = []
for hog in sorted(d for d in os.listdir(root) if d.startswith("Inferred_Genetree_")):
    hd = os.path.join(root, hog)
    for gene in os.listdir(hd):
        base = LONG + os.path.join(hd, gene, "Codeml_Setup_codeml_input")
        res = {}
        for lab, sub in (("M0", os.path.join("cleaned", "m0", "Omega0_5", "out")),
                         ("branch", os.path.join("cleaned_Aegilopsspeltoides", "model_branch", "Omega0_5", "out"))):
            p = os.path.join(base, sub)
            if not os.path.exists(p): continue
            txt = open(p, encoding="utf-8", errors="replace").read()
            m = re.search(r"N\*dN\s+S\*dS\s*\n\s*\n(.*?)\n\s*\n", txt, re.S)
            br = {f[0]: (float(f[7]), float(f[8])) for f in (l.split() for l in m.group(1).splitlines())}
            fo, ou = br["4..1"], br["4..2"]   # 1 = Ae. speltoides (focal), 2 = Ae. mutica (outgroup)
            res[lab] = (fo, ou, fo[0]/(fo[0]+fo[1]) - (fo[0]+ou[0])/(fo[0]+ou[0]+fo[1]+ou[1]))
        if len(res) == 2: rows.append((hog, res))
print("HOG        | M0: focal(NdN,SdS) outgroup(NdN,SdS) dDoS | branch model: focal outgroup dDoS")
for hog, r in rows[:8]:
    a, b = r["M0"], r["branch"]
    print(f"{hog[-10:]} | {a[0]} {a[1]} {a[2]:+.4f} | {b[0]} {b[1]} {b[2]:+.4f}")
for lab in ("M0", "branch"):
    d = [r[lab][2] for _, r in rows]
    print(f"{lab:6s} n={len(d)} median dDoS={st.median(d):+.5f} min={min(d):+.4f} max={max(d):+.4f}")
