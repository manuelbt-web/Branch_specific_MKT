"""Download step (alignment: 07_align.R). Local alignment identity of candidate proteins to characterised proteins (UniProt, downloaded). Run from functional/interpro."""
import urllib.request,urllib.parse,re,sys
sys.stdout.reconfigure(encoding='utf-8')
def get(q,n=6):
    u='https://rest.uniprot.org/uniprotkb/search?'+urllib.parse.urlencode(dict(query=q,format='fasta',size=n))
    t=urllib.request.urlopen(u,timeout=30).read().decode(); o={}
    for b in t.split('>')[1:]:
        h,*s=b.split('\n'); o[h[:75]]=''.join(s)
    return o
s={};k=None
for l in open('proteins_full.fasta'):
    if l[0]=='>': k=re.split(r'\s',l[1:])[0]; s[k]=''
    else: s[k]+=l.strip().replace('*','').replace('.','')
J={'EVM0018390.1':['gene:GAMYB AND reviewed:true','gene_exact:GAMYB AND taxonomy_id:4565','gene_exact:MYB33 AND taxonomy_id:3702 AND reviewed:true'],
'Ammut_EIv1.0_0486830.1':['gene:At5g06970 AND taxonomy_id:3702','gene:PATROL1'],
'EVM0039207.1':[f'gene_exact:ABCC{i} AND taxonomy_id:3702 AND reviewed:true' for i in(1,2,3,4,5,8,10,13,14)]+['gene:ABCC13 AND taxonomy_id:4530','gene:MRP3 AND taxonomy_id:4565','gene:ABCC3 AND taxonomy_id:4565','gene:ABCC13 AND taxonomy_id:4565','gene:MRP1 AND taxonomy_id:4565'],
'EVM0010732.1':[f'gene_exact:TMK{i} AND taxonomy_id:3702 AND reviewed:true' for i in(1,2,3,4)],
'EVM0020846.1':['gene_exact:FER AND taxonomy_id:3702 AND reviewed:true','gene_exact:THE1 AND taxonomy_id:3702 AND reviewed:true','gene_exact:HERK1 AND taxonomy_id:3702 AND reviewed:true','gene:FLR1 AND taxonomy_id:39947'],
'EVM0027245.1':[f'gene_exact:RSH{i} AND taxonomy_id:3702 AND reviewed:true' for i in(1,2,3)]+['gene_exact:CRSH AND taxonomy_id:3702'],
'EVM0039535.1':['gene_exact:KTNA1 AND taxonomy_id:3702','gene_exact:AAA1 AND taxonomy_id:3702 AND reviewed:true'],
'EVM0038232.1':[f'gene_exact:CAT{i} AND taxonomy_id:3702 AND reviewed:true' for i in range(1,10)],
'Ammut_EIv1.0_0140290.1':[f'gene_exact:PLC{i} AND taxonomy_id:3702 AND reviewed:true' for i in range(1,8)]}

import json
T={'EVM0018390.1':['TraesCS3A02G336500','TraesCS3B02G367500'],'Ammut_EIv1.0_0486830.1':['TraesCS4A02G104100'],'EVM0039207.1':['TraesCS2B02G485600']}
def ens(g):
    u=f'https://rest.ensembl.org/sequence/id/{g}?type=protein;multiple_sequences=1;content-type=application/json'
    return {g+'|'+r['id']:r['seq'] for r in json.load(urllib.request.urlopen(u,timeout=30))}
def hom(g):
    u=f'https://rest.ensembl.org/homology/id/triticum_aestivum/{g}?compara=plants;type=paralogues;format=condensed;content-type=application/json'
    d=json.load(urllib.request.urlopen(u,timeout=60)); return [(h['id'],h['type']) for h in d['data'][0]['homologies'] if 'homoeo' in h['type']]
try: print('homoeologues of TraesCS3A02G336500',hom('TraesCS3A02G336500'))
except Exception as e: print('hom',e)
with open('raw/characterised_refs.tsv','w',encoding='utf-8') as f:
    for p,qs in J.items():
        seen={}
        for x in qs:
            try: seen.update(get(x,3))
            except Exception as e: print(x,e)
        for g in T.get(p,[]):
            try: seen.update(ens(g))
            except Exception as e: print(g,e)
        for h,v in seen.items(): f.write(chr(9).join([p,s[p],h,v])+chr(10))
