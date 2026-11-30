import csv,json,hashlib,urllib.request,difflib,sys
sys.stdout.reconfigure(encoding="utf-8")
R={r["gene"]:r for r in json.load(open("raw/records.json"))}
a={}
for r in csv.DictReader(open("../../pathways_ppi/downloads/biomart_taestivum_uniprot.tsv"),delimiter="\t"):
    v=r["UniProtKB generic accession number (TrEMBL or SwissProt not differentiated) ID"]
    if v:a.setdefault(r["Transcript stable ID"].split(".")[0],[]).append(v)
for g in("EVM0018390","Ammut_EIv1.0_0486830","EVM0046547","EVM0039207"):
    r=R[g];w=r["wheat"].split(".")[0];acc=sorted(set(a.get(w,[])));print(g,r["wheat"],acc)
    for x in acc:
        s="".join(urllib.request.urlopen(f"https://rest.uniprot.org/uniprotkb/{x}.fasta",timeout=60).read().decode().split("\n")[1:])
        q=json.loads(urllib.request.urlopen("https://www.ebi.ac.uk/interpro/matches/api/matches/"+hashlib.md5(s.encode()).hexdigest().upper(),timeout=60).read())
        i=sum(b.size for b in difflib.SequenceMatcher(None,r["prot"],s,False).get_matching_blocks())/max(len(s),len(r["prot"]))
        print("  ",x,len(s),len(r["prot"]),round(i,2),q.get("found"),sorted({(m["signature"]["entry"]["accession"],m["signature"]["entry"]["description"]) for m in q.get("matches",[]) if m["signature"].get("entry")}))
        json.dump(q,open(f"raw/uniprot_{g}_{x}.json","w"))
