"""Full proteins (species *_CDS_proteins.fasta) of the candidates + T. aestivum ortholog proteins (Ensembl Plants REST);
InterPro Matches API (pre-computed InterProScan, MD5 only). Run from functional/interpro: script <dir of extracted proteins>"""
import csv,sys,re,json,hashlib,urllib.request,time
T=sys.argv[1]; norm=lambda g:re.sub(r"[.][0-9]+$","",g.replace("transcript:","").replace("transcript_",""))
G=[(r["species"],r["gene"]) for r in csv.DictReader(open("../../acceleration/results/accelerated_candidates.tsv"),delimiter="\t") if r["lrt"]=="codeml_rerun"]+[("tauschii","AET3Gv21118800"),("tauschii","AET3Gv21182100")]
rec=[];fa=open("proteins_full.fasta","w",newline="\n")
for sp in("speltoides","mutica","tauschii"):
    s={}
    for l in open(f"{T}/{sp}/{sp}_CDS_proteins.fasta"):
        if l[0]==">": k=l[1:].split()[0]; s[k]=""
        else: s[k]+=l.strip()
    orth={norm(r["gene_id"]):r["aestivum_ortholog"] for r in csv.DictReader(open(f"../../pathways_ppi/pathways/mkt/{sp}/branch_specific_MKT_results.tsv"),delimiter="\t")}
    for q,g in G:
        if q!=sp: continue
        k=[x for x in s if norm(x)==norm(g)]
        p=s[k[0]].rstrip("*").rstrip(".") if k else ""
        print(sp,g,k,len(p),p[:1],"X",p.count("X"),"stop",p.count("*"),orth.get(g))
        fa.write(f">{k[0] if k else g}\n{p}\n"); rec.append([sp,g,k[0] if k else "",p,orth.get(g,"NA")])
fa.close()
for r in rec:
    try:
        u=urllib.request.Request(f"https://rest.ensembl.org/sequence/id/{r[4]}?type=protein",headers={"Content-Type":"text/plain"})
        r.append(urllib.request.urlopen(u,timeout=60).read().decode().strip())
    except Exception as e: r.append("")
    time.sleep(.3)
md=lambda p:hashlib.md5(p.encode()).hexdigest().upper()
m=sorted({md(x) for r in rec for x in (r[3],r[5]) if x})
u=urllib.request.Request("https://www.ebi.ac.uk/interpro/matches/api/matches",data=json.dumps({"md5":m}).encode(),headers={"Content-Type":"application/json"})
j=json.loads(urllib.request.urlopen(u,timeout=120).read()); json.dump(j,open("raw/matches.json","w"))
res={x["md5"]:x for x in j["results"]}
for r in rec: print(r[0],r[2],"own found:",res.get(md(r[3]),{}).get("found"),"| wheat",r[4],len(r[5]),res.get(md(r[5]),{}).get("found") if r[5] else None)
json.dump([dict(zip(("sp","gene","tid","prot","wheat","wheat_prot"),r)) for r in rec],open("raw/records.json","w"))
