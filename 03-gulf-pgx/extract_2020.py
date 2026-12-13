#!/usr/bin/env python3
"""Machine-readable numeric rows only; S3 clinical annotation prose is not copied."""
from pathlib import Path
import os, subprocess, re, csv
D=Path(__file__).resolve().parent
C=Path(os.environ.get('PGX_SOURCE_DIR', D/'source_cache'))
raw=subprocess.check_output(['pdftotext','-layout',str(C/'emirates_2020_supp.pdf'),'-']).decode('utf-8')
num=r'(?:[01](?:\.\d+)?|\.\d+)'
sa=re.compile(r'^\s*([A-Z][A-Z0-9-]*)\s+(\*\s*[^\s]+)\s+(rs\d+)\s+('+num+r')\s+(\d+)\s+(\d+)\s*$')
sb=re.compile(r'^\s*([A-Z][A-Z0-9-]*)\s+(\*\S+/\*\S+)\s+('+num+r')(?=\s|$)')
section='';ans=[]; skipped=[]
lines=raw.split('\n') # pdftotext -layout; do NOT count form feeds as extra source lines.
for idx,line in enumerate(lines):
    n=idx+1
    if line.lstrip().startswith('S3-a.'):section='S3-a';continue
    if line.lstrip().startswith('S3-b.'):section='S3-b';continue
    if not section:continue
    m=(sa if section=='S3-a' else sb).match(line)
    if m:
        if section=='S3-a':gene,allele,rs,f,het,hom=m.groups();unit='source variant frequency'
        else:
            gene,allele,f=m.groups();rs=het=hom='';unit='participant diplotype proportion'
            # Exclude word-wrapped allele identifiers rather than guessing the suffix.
            if idx+1<len(lines) and re.fullmatch(r'\s+[A-Za-z0-9]{1,5}\s*',lines[idx+1]) and lines[idx+1].strip().isalpha():
                skipped.append([section,n,gene,allele,'possible wrapped identifier']);continue
        assert 0<=float(f)<=1
        ans.append([section,n,gene,allele,rs,f,het,hom,unit]);continue
    m=re.match(r'^\s*([A-Z][A-Z0-9-]*)\s+(\*\S*)',line)
    if m:skipped.append([section,n,*m.groups(),'composite, incomplete or nonstandard row; inspect PDF'])
for name,columns,rows in [('emirati_2020_focused_rows.tsv',['section','pdftotext_source_line','gene_as_printed','allele_or_diplotype_as_printed','rsid','frequency_as_printed','heterozygotes','homozygotes','unit'],ans),('emirati_2020_unparsed_rows.tsv',['section','pdftotext_source_line','gene_as_printed','first_allele_token','reason'],skipped)]:
    with (D/name).open('w',newline='') as h:
        w=csv.writer(h,delimiter='\t');w.writerow(columns);w.writerows(rows)
print('numeric rows',len(ans),'review flags',len(skipped))
