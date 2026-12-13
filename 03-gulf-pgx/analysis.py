#!/usr/bin/env python3
from math import sqrt
from pathlib import Path
import csv
D=Path(__file__).resolve().parent

def wilson(k,n,z=1.959963984540054):
    p=k/n; den=1+z*z/n; cen=(p+z*z/(2*n))/den; half=z*sqrt(p*(1-p)/n+z*z/(4*n*n))/den
    return 1000*p,1000*(cen-half),1000*(cen+half)
table=list(csv.DictReader((D/'qatar_2022_table1_focused.csv').open()))
def endpoint(gene,pred):
    selected=[r for r in table if r['gene']==gene and pred(r['phenotype_or_genotype'])]
    assert len(selected)==2 and {int(r['denominator_qgp']) for r in selected}=={6045}
    return sum(int(r['source_n']) for r in selected)
clop=endpoint('CYP2C19',lambda s:s in {'Intermediate metabolizer','Poor metabolizer'})
war=endpoint('VKORC1',lambda s:s.endswith(('(AA)','(GA)')))
rows=[]
# The first row is conditional on the abstract's printed n=119. It is not
# reconciled with Figure 4 and is not a national estimate.
for study,flag,k,n,source,status,qual in [
 ('Emirati 2024','CYP2C19 IM/PM — abstract count only (conditional)',119,298,'Khasawneh et al. 2024 abstract: n=119; Figure 4 prints a conflicting 37.3% aggregate','conditional_source_reading','Conditional Wilson interval only; conflicts with Figure 4; no national inference'),
 ('Qatar 2022','CYP2C19 IM+PM — observed phenotype-specific count',clop,6045,'Jithesh et al. 2022 Table 1: IM 1197 + PM 113','verified_observed_count','RM 1804, URM 395 and all-group total 3509 are separate'),
 ('Qatar 2022','VKORC1 rs9923231 AA+GA — observed genotype count',war,6045,'Jithesh et al. 2022 Table 1: AA 1596 + GA 2799','verified_observed_count','Genotype fraction only; not a warfarin-use or dose estimate'),
]:
    rate,lo,hi=wilson(k,n); rows.append([study,flag,k,n,rate,lo,hi,source,status,qual])
with (D/'calculated_rates_per_1000.csv').open('w',newline='') as f:
    w=csv.writer(f); w.writerow(['study','phenotype_or_flag','observed_n','denominator','per_1000','wilson95_low','wilson95_high','source_row_or_table','estimate_status','qualification']); w.writerows(rows)
assert clop==1310 and abs(100*clop/6045-21.67)<0.02
assert war==4395 and abs(100*war/6045-72.68)<0.05
assert abs(100*119/298-39.93)<0.02
print('PASS',len(rows),'rate rows')
