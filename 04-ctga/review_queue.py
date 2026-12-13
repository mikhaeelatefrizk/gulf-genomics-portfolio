#!/usr/bin/env python3
"""Order manual-review tasks, NOT clinical risk or pathogenicity. No network calls."""
import argparse, csv
from pathlib import Path


def review(row):
    reasons=[]
    if row['vep_status']!='present': reasons.append('VEP output missing or did not match allele and build')
    if row['gnomad_status']=='missing': reasons.append('gnomAD request or dataset result incomplete')
    if row['vep_status']=='present' and not row.get('vep_transcript'): reasons.append('no selected transcript')
    if row['gnomad_status']=='present' and not (row.get('genome_an') or row.get('exome_an')): reasons.append('allele number unavailable')
    has_missense='missense_variant' in (row.get('vep_consequence') or '').split(',')
    if reasons:
        queue='1_verify_technical_inputs'
    elif row['gnomad_status']=='absent':
        queue='2_verify_population_coverage'; reasons.append('not found does not establish adequate coverage or PM2')
    else:
        queue='3_review_gene_condition_evidence'; reasons.append('check ancestry-specific AF, AN, disease model and gene-specific rules')
    if has_missense:
        reasons.append('calibrate one predictor before considering PP3/BP4; do not stack correlated predictors')
    return {**{k:row.get(k,'') for k in ('variant_id','vep_gene','vep_transcript','vep_hgvsc','gnomad_status','genome_ac','genome_an','exome_ac','exome_an')},'queue':queue,'work_to_do':'; '.join(reasons),'clinical_classification':'not assigned','acmg_codes_applied':'none'}


def main():
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('input',type=Path);p.add_argument('output',type=Path); a=p.parse_args()
    with a.input.open() as f: rows=sorted((review(r) for r in csv.DictReader(f,delimiter='\t')),key=lambda r:(r['queue'],r['variant_id']))
    if not rows: p.error('no annotated rows')
    with a.output.open('w',newline='') as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0]),delimiter='\t');w.writeheader();w.writerows(rows)

if __name__=='__main__': main()
