"""Download the proteins cited in the text + rice orthologues (Ensembl Compara) of the wheat orthologues of the candidates. Appends to raw/cited_refs.tsv"""
import urllib.request,urllib.parse,json,re,sys,time
sys.stdout.reconfigure(encoding='utf-8')
s={};k=None
for l in open('proteins_full.fasta'):
    if l[0]=='>': k=re.split(r'\s',l[1:])[0]; s[k]=''
    else: s[k]+=l.strip().replace('*','').replace('.','')
def U(u):
    for i in range(3):
        try: return urllib.request.urlopen(u,timeout=40).read().decode()
        except Exception as e: er=e; time.sleep(2)
    print('FAIL',u[:140],er); return ''
def up(q,n=25): return 'https://rest.uniprot.org/uniprotkb/search?'+urllib.parse.urlencode(dict(query=q,format='fasta',size=n))
Q={'EVM0027825.1':['gene:BIR1 AND taxonomy_id:4565','gene_exact:BIR1 AND taxonomy_id:3702','gene:PEPR2 AND taxonomy_id:3702 AND reviewed:true','gene:At2g33170','gene_exact:RGFR1 AND taxonomy_id:3702','gene_exact:GSO1 AND taxonomy_id:3702','gene:MSP1 AND taxonomy_id:39947','gene:At5g63930','gene:At1g17230'],
'EVM0024825.1':['"aspartic protease 1" AND taxonomy_id:4565','gene:APP1 AND taxonomy_id:4565','nepenthesin AND taxonomy_id:4513 AND existence:1','gene:NEP1 AND taxonomy_id:4513','protein_name:nepenthesin AND taxonomy_id:112509','gene:A36 AND taxonomy_id:3702'],
'EVM0027245.1':['gene:RSH AND taxonomy_id:4565','gene:RSH2 AND taxonomy_id:39947','gene:RSH3 AND taxonomy_id:39947'],
'Ammut_EIv1.0_0140290.1':['gene:PLC1 AND taxonomy_id:4565','gene:PLC AND taxonomy_id:4565','gene:PLC1 AND taxonomy_id:39947','gene:PLC4 AND taxonomy_id:39947'],
'EVM0039207.1':['gene:ABCC1 AND taxonomy_id:39947','gene:OsJ_16201','"ABC transporter C family member" AND taxonomy_id:39947','gene:Os04g0620000'],
'EVM0010732.1':['gene:TMK AND taxonomy_id:39947','gene:TMK AND taxonomy_id:4530','gene:WSS1 AND taxonomy_id:39947'],
'EVM0020846.1':['gene:FLR1 AND taxonomy_id:39947','FERONIA AND taxonomy_id:39947','gene:FLR AND taxonomy_id:4530','gene:ANX1 AND taxonomy_id:3702','gene:HERK2 AND taxonomy_id:3702','gene:CVY1 AND taxonomy_id:3702','gene:At2g39360','gene:At5g24010','gene:At1g30570','gene:At4g39110','gene:At5g59700'],
'EVM0018390.1':['gene:GAMYB AND taxonomy_id:4565','gene:GAMYB AND taxonomy_id:4513','gene:MYB AND taxonomy_id:4565 AND "GAMYB"']}
f=open('raw/cited_refs.tsv','w',encoding='utf-8'); add=lambda p,h,q:f.write(chr(9).join([p,s[p],h,q])+chr(10))
for p,qs in Q.items():
    for q in qs:
        for b in U(up(q)).split('>')[1:]:
            h,*x=b.split('\n'); g=re.search(r'GN=(\S+)',h); o=re.search(r'OX=(\d+)',h)
            add(p,h.split('|')[1]+' '+(g.group(1) if g else '')+' '+h.split(' ',1)[1][:40]+' '+(o.group(1) if o else ''),''.join(x))
G={'EVM0018390.1':'TraesCS3B02G367500','EVM0039207.1':'TraesCS2B02G485600','EVM0024825.1':'TraesCS7B02G297200','EVM0010732.1':'TraesCS2B02G602000','EVM0027825.1':'TraesCS2A02G360300','EVM0020846.1':'TraesCS2B02G484700','EVM0020069.1':'TraesCS5B02G280500','Ammut_EIv1.0_0140290.1':'TraesCS2D02G082000','EVM0027245.1':None}
for l in open('../../pathways_ppi/pathways/mkt/speltoides/branch_specific_MKT_results.tsv'):
    if l.startswith('EVM0027245'): G['EVM0027245.1']=l.split('\t')[1].split('.')[0]
for p,g in G.items():
    for sp in ('oryza_sativa','arabidopsis_thaliana'):
        t=U(f'https://rest.ensembl.org/homology/id/triticum_aestivum/{g}?compara=plants;type=orthologues;target_species={sp};format=condensed;content-type=application/json')
        try: print('ORTH',p,g,sp,[(h['id'],h['type']) for h in json.loads(t)['data'][0]['homologies']])
        except Exception as e: print('ORTH',p,g,sp,'none',str(e)[:50])
    t=U(f'https://rest.ensembl.org/homology/id/triticum_aestivum/{g}?compara=plants;type=paralogues;format=condensed;target_species=triticum_aestivum;content-type=application/json')
    try: print('  HOMOEO',[(h['id'],h['type']) for h in json.loads(t)['data'][0]['homologies'] if 'homoe' in h['type']])
    except Exception: pass
