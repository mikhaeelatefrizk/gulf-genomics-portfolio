from pathlib import Path
import os
import requests,time,csv
url='https://gnomad.broadinstitute.org/api'
variants={'rs4244285':'10-94781859-G-A','rs1057910':'10-94981296-A-C','rs9923231':'16-31096368-C-T','rs4149056':'12-21178615-T-C','rs2108622':'19-15879621-C-T'}
q='''query($variantId:String!,$dataset:DatasetId!){variant(variantId:$variantId,dataset:$dataset){variant_id reference_genome chrom pos ref alt rsids genome{ac an af populations{id ac an}}}}'''
out=[]
for rs,vid in variants.items():
    for attempt in range(4):
        time.sleep(5)
        r=requests.post(url,json={'query':q,'variables':{'variantId':vid,'dataset':'gnomad_r4'}},headers={'User-Agent':'Mozilla/5.0','Content-Type':'application/json'},timeout=60)
        if r.status_code==200:
            d=r.json().get('data',{}).get('variant')
            if d and rs in d['rsids'] and vid==d['variant_id']:
                out.append({'rsid':rs,'dataset':'gnomAD v4.1.2 / gnomad_r4','build':d['reference_genome'],'variant_id':d['variant_id'],'chrom':d['chrom'],'pos':d['pos'],'ref':d['ref'],'alt':d['alt'],'population':'global genomes','AC':d['genome']['ac'],'AN':d['genome']['an'],'AF':d['genome']['af']})
                for p in d['genome']['populations']:
                    if p['id'] in {'mid','sas','nfe','afr','eas','amr','fin','asj'}:
                        out.append({'rsid':rs,'dataset':'gnomAD v4.1.2 / gnomad_r4','build':d['reference_genome'],'variant_id':d['variant_id'],'chrom':d['chrom'],'pos':d['pos'],'ref':d['ref'],'alt':d['alt'],'population':p['id'],'AC':p['ac'],'AN':p['an'],'AF':p['ac']/p['an'] if p['an'] else None})
                break
        if attempt==3: out.append({'rsid':rs,'dataset':'gnomAD v4.1.2 / gnomad_r4','build':'','variant_id':vid,'chrom':'','pos':'','ref':'','alt':'','population':'QUERY_FAILED','AC':'','AN':'','AF':''})
with open(Path(__file__).resolve().parent/'gnomad_key_variants.csv','w',newline='') as f:
    w=csv.DictWriter(f,fieldnames=['rsid','dataset','build','variant_id','chrom','pos','ref','alt','population','AC','AN','AF']); w.writeheader(); w.writerows(out)
print('wrote',len(out))
