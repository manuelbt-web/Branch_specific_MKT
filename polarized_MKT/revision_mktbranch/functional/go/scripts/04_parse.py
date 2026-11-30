import re,html,csv,glob,os,sys
sys.stdout.reconfigure(encoding="utf-8")
for f in sorted(glob.glob("raw/*.html")):
    t=open(f,encoding="utf-8").read(); m=re.search(r"<table.*?id='go_table'.*?</table>",t,re.S)
    if not m: print(f,"NO TABLE"); continue
    h=[html.unescape(re.sub("<[^>]+>","",x)).strip() for x in re.findall(r"<th.*?</th>",m[0],re.S)]
    rows=[[html.unescape(re.sub("<[^>]+>","",x)).strip() for x in re.findall(r"<td.*?</td>",r,re.S)] for r in re.findall(r"<tr.*?(?=<tr|</table>)",m[0],re.S)]
    rows=[r for r in rows if len(r)==len(h)]
    n=os.path.basename(f)[:-5]; csv.writer(open(f"tables_{n}.tsv","w",newline="",encoding="utf-8"),delimiter="\t").writerows([h]+rows)
    print("==",n,h,len(rows))
    i=h.index("p.adjust"); p=h.index("pvalue"); rows.sort(key=lambda r:float(r[p]))
    if "tested" not in n:
        print("  n padj<.05:",sum(float(r[i])<.05 for r in rows)); [print("  ",*[c[:60] for c in r[:7]]) for r in rows[:6]]
