#!/usr/bin/env python3
from pathlib import Path
import os, csv
from openpyxl import load_workbook
D=Path(__file__).resolve().parent; C=Path(os.environ.get('PGX_SOURCE_DIR',D/'source_cache'))
read=lambda name: list(csv.DictReader((D/name).open()))
k={r['rsid']:r for r in read('1000g_key_variants.csv') if r['population']=='ALL'}
g={r['rsid']:r for r in read('gnomad_key_variants.csv') if r['population']=='global genomes'}
assert set(k)==set(g) and len(g)==5
w=load_workbook(C/'qatar_2022_datasets.xlsx',read_only=True,data_only=True)
s=next(z for z in w if z.title.startswith('S15 '));q={}
for n,row in enumerate(s.values,1):
    rs=row[0]
    if rs not in k:continue
    assert rs not in q and (str(row[2]),str(row[3]),row[4],row[5])==tuple(k[rs][f] for f in ('chrom','pos','ref','alt'))
    q[rs]=(row[6],f'{s.title}!G{n}')
# Source-published 2020 Table 3 reports AF but not the oriented REF/ALT in that table.
uae2020={'rs4244285':0.151,'rs1057910':0.07071,'rs4149056':0.187,'rs2108622':0.4592}
with (D/'selected_reference_comparison.csv').open('w',newline='') as h:
    writer=csv.writer(h);writer.writerow(['rsid','GRCh37_variant','GRCh38_variant','Qatar_ALT_AF','Qatar_cell','gnomAD_genomes_AC','gnomAD_genomes_AN','gnomAD_genomes_ALT_AF','phase3_AC','phase3_AN','phase3_ALT_AF','Emirati_2020_Table3_AF_as_printed_orientation_not_verified','Emirati_2024_Table2_fraction_as_printed_orientation_not_verified'])
    for rs,a in g.items():
        b=k[rs];assert (a['ref'],a['alt'])==(b['ref'],b['alt'])
        writer.writerow([rs,b['variant_id'],a['variant_id'],*q.get(rs,('','not in S15; no AF imputed')),a['AC'],a['AN'],a['AF'],b['AC'],b['AN'],b['AF'],uae2020.get(rs,''),0.193 if rs=='rs4244285' else ''])
print('Reference comparisons:',len(g),'Qatar S15 matched:',len(q))
