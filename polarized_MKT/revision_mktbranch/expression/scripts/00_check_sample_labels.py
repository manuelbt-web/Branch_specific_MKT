import csv,re,sys
sys.stdout.reconfigure(encoding="utf-8")
E=sys.argv[1];D=sys.argv[2]
t=open(D+"/render_expression.R",encoding="utf-8").read()
for a in ["SRP064598","SRP045409","SRP041017","ERP009837","DRP000768","ERP013829"]:
    blk=t.split(a+"_count.tsv")[1].split("sample_conditions = c(")[1]
    d=1;i=0
    while d:
        d+={"(":1,")":-1}.get(blk[i],0);i+=1
    blk=blk[:i-1]
    lab=[]
    for m in re.finditer(r'rep\("([^"]+)",\s*(\d+)\)|"([^"]+)"',blk): lab+= [m[1]]*int(m[2]) if m[1] else [m[3]]
    h=open(f"{D}/{a}_count.tsv").readline().split()[1:]
    e={r["run_accession"]:r for r in csv.DictReader(open(f"{E}/{a}.tsv",encoding="utf-8"),delimiter="\t")}
    print("==",a,len(h),len(lab))
    for s,l in zip(h,lab):
        r=e.get(s,{})
        print(s,"|",l,"|"," ; ".join(dict.fromkeys(str(r.get(k,""))[:70] for k in("sample_title","experiment_title","library_name","sample_alias","tissue_type") if r.get(k))))
