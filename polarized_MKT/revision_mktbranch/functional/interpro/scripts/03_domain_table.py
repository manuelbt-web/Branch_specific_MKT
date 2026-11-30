import json,hashlib,csv,sys,urllib.request,difflib
sys.stdout.reconfigure(encoding="utf-8")
R=json.load(open("raw/records.json")); M={x["md5"]:x for x in json.load(open("raw/matches.json"))["results"]}
md=lambda p:hashlib.md5(p.encode()).hexdigest().upper()
for r in R:   # retry through the gene when the transcript id is unknown to Ensembl REST
    if not r["wheat_prot"] and not M[md(r["prot"])]["found"]:
        g=r["wheat"].split(".")[0]
        try:
            t=json.loads(urllib.request.urlopen(urllib.request.Request(f"https://rest.ensembl.org/lookup/id/{g}?expand=1",headers={"Content-Type":"application/json"}),timeout=60).read())
            for tr in t["Transcript"]:
                p=urllib.request.urlopen(urllib.request.Request(f"https://rest.ensembl.org/sequence/id/{tr['id']}?type=protein",headers={"Content-Type":"text/plain"}),timeout=60).read().decode().strip()
                q=json.loads(urllib.request.urlopen(f"https://www.ebi.ac.uk/interpro/matches/api/matches/{md(p)}",timeout=60).read())
                if q.get("found"): r["wheat"]=tr["id"];r["wheat_prot"]=p;M[md(p)]=q;print("retry ok",r["gene"],tr["id"],len(p));break
        except Exception as e: print("retry failed",r["gene"],r["wheat"],e)
out=[]
for r in R:
    own=M.get(md(r["prot"]),{}).get("found"); p=r["prot"] if own else r["wheat_prot"]
    if not p or not M.get(md(p),{}).get("found"): print("==",r["tid"],"NONE");continue
    idn=1 if own else sum(b.size for b in difflib.SequenceMatcher(None,r["prot"],p,False).get_matching_blocks())/max(len(p),len(r["prot"]))
    src="own sequence" if own else r["wheat"]
    ent=set();sig=[]
    for m in M[md(p)]["matches"]:
        s=m["signature"]; e=s.get("entry") or {}
        db=s["signatureLibraryRelease"]["library"]
        loc=",".join(f"{l['start']}-{l['end']}" for l in m["locations"][:3])
        if e: ent.add((e["accession"],e["description"],e["type"]))
        out.append([r["sp"],r["tid"],src,round(idn,3),db,s["accession"],s.get("description") or s.get("name"),e.get("accession",""),e.get("description",""),loc,m.get("evalue")])
        if db in("CDD","Pfam","PROSITE patterns","PROSITE profiles","CATH-Gene3D","PANTHER") and not (db=="CATH-Gene3D"): sig.append(f"{db}:{s['accession']} {s.get('description') or s.get('name')}")
    print("==",r["sp"],r["tid"],len(r["prot"]),"aa via",src,"id~%.2f"%idn);print("   ENT:","; ".join(sorted(f"{a} {b} [{c}]" for a,b,c in ent)));print("   SIG:","; ".join(sorted(set(sig)))[:420])
w=csv.writer(open("results/interpro_matches.tsv","w",newline="",encoding="utf-8"),delimiter="\t");w.writerow("species protein source identity_to_source database signature signature_desc interpro interpro_desc locations evalue".split());w.writerows(out)
