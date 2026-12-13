#!/usr/bin/env python3
"""Reproducible extraction for 03-gulf-pgx.

Raw inputs are fetched to PGX_SOURCE_DIR (default: source_cache/).
Every non-empty Qatar workbook cell is retained with its original coordinate.
"""
from __future__ import annotations
import os, csv, re, zipfile, xml.etree.ElementTree as ET
from pathlib import Path
from openpyxl import load_workbook
from openpyxl.utils import get_column_letter

DELIV = Path(__file__).resolve().parent
WORK = Path(os.environ.get('PGX_SOURCE_DIR', DELIV/'source_cache'))

def norm(v):
    return '' if v is None else str(v).replace('\xa0', ' ').strip()

def docx_tables(path: Path):
    ns = {'w': 'http://schemas.openxmlformats.org/wordprocessingml/2006/main'}
    with zipfile.ZipFile(path) as z:
        root = ET.fromstring(z.read('word/document.xml'))
    for ti, table in enumerate(root.findall('.//w:tbl', ns), 1):
        for ri, tr in enumerate(table.findall('./w:tr', ns), 1):
            cells = [' '.join(x.text or '' for x in tc.findall('.//w:t', ns)).strip() for tc in tr.findall('./w:tc', ns)]
            yield ti, ri, cells

# 2024 DOCX tables: preserve table and source-row coordinates.
supp_rows = []
for fn in ('emirati_clopidogrel_2024_s1.docx', 'emirati_clopidogrel_2024_s2.docx'):
    for ti, ri, cells in docx_tables(WORK / fn):
        supp_rows.append([fn, ti, ri, *cells])
with (DELIV / 'emirati_clopidogrel_2024_supplement_cells.csv').open('w', newline='') as f:
    fields = ['file', 'table_no', 'source_row'] + [f'cell_{i}' for i in range(1, 17)]
    w = csv.DictWriter(f, fieldnames=fields); w.writeheader()
    for row in supp_rows:
        row = row + [''] * (19 - len(row)); w.writerow(dict(zip(fields, row)))

# Qatar workbook: one record for every non-empty cell, including headers.
wb = load_workbook(WORK / 'qatar_2022_datasets.xlsx', data_only=True, read_only=True)
cell_fields = ['source','supplement','source_row','source_column','coordinate','row_label','column_header_context','cell_value']
cell_rows = []
for ws in wb.worksheets:
    values = [[c.value for c in row] for row in ws.iter_rows()]
    for ri, row in enumerate(values, 1):
        row_label = next((norm(x) for x in row if norm(x)), '')
        for ci, value in enumerate(row, 1):
            val = norm(value)
            if not val: continue
            context = [norm(values[hr][ci-1]) for hr in range(min(3, len(values))) if ci <= len(values[hr]) and norm(values[hr][ci-1])]
            cell_rows.append({'source':'Jithesh et al. 2022','supplement':ws.title,'source_row':ri,'source_column':ci,'coordinate':f'{get_column_letter(ci)}{ri}','row_label':row_label,'column_header_context':' | '.join(context),'cell_value':val})
with (DELIV / 'qatar_2022_supplement_long.csv').open('w', newline='') as f:
    w = csv.DictWriter(f, fieldnames=cell_fields); w.writeheader(); w.writerows(cell_rows)

# Full published Table 1 snapshot, retained as source counts.
table1 = [
('CACNA1S','Potent volatile anesthetic agents; succinylcholine','Malignant hyperthermia susceptibility','0 (0)','0','0'),
('CYP2B6','Efavirenz','Poor metabolizer','497 (8.22)','2781 (46.0)','1295 (51.72)'),
('CYP2B6','Efavirenz','Intermediate metabolizer','2284 (37.78)','2781 (46.0)','1295 (51.72)'),
('CYP2C9','Phenytoin; NSAIDs','Intermediate metabolizer','1832 (30.31)','1931 (31.94)','588 (23.48)'),
('CYP2C9','Phenytoin; NSAIDs','Poor metabolizer','99 (1.64)','1931 (31.94)','588 (23.48)'),
('CYP2C19','Clopidogrel; voriconazole; antidepressants; proton pump inhibitors','Rapid metabolizer','1804 (29.84)','3509 (58.05)','1483 (59.23)'),
('CYP2C19','Clopidogrel; voriconazole; antidepressants; proton pump inhibitors','Ultrarapid metabolizer','395 (6.53)','3509 (58.05)','1483 (59.23)'),
('CYP2C19','Clopidogrel; voriconazole; antidepressants; proton pump inhibitors','Poor metabolizer','113 (1.87)','3509 (58.05)','1483 (59.23)'),
('CYP2C19','Clopidogrel; voriconazole; antidepressants; proton pump inhibitors','Intermediate metabolizer','1197 (19.8)','3509 (58.05)','1483 (59.23)'),
('CYP2D6','Atomoxetine; codeine; ondansetron; tropisetron; tamoxifen; antidepressants','Poor metabolizer','114 (1.89)','2038 (33.71)','982 (39.22)'),
('CYP2D6','Atomoxetine; codeine; ondansetron; tropisetron; tamoxifen; antidepressants','Ultrarapid metabolizer','517 (8.55)','2038 (33.71)','982 (39.22)'),
('CYP2D6','Atomoxetine; codeine; ondansetron; tropisetron; tamoxifen; antidepressants','Intermediate metabolizer','1407 (23.28)','2038 (33.71)','982 (39.22)'),
('CYP3A5','Tacrolimus','Extensive metabolizer (CYP3A5 expressor)','86 (1.42)','1082 (17.9)','1191 (47.56)'),
('CYP3A5','Tacrolimus','Intermediate metabolizer (CYP3A5 expressor)','996 (16.48)','1082 (17.9)','1191 (47.56)'),
('DPYD','Fluoropyrimidines','Intermediate metabolizer','9 (0.15)','9 (0.15)','10 (0.4)'),
('HLA-A','Carbamazepine','Risk of SJS/TEN; HLA-A*31:01 Hom','10 (0.16)','333 (5.43)','125 (4.99)'),
('HLA-A','Carbamazepine','Risk of SJS/TEN; HLA-A*31:01 Het','323 (5.27)','333 (5.43)','125 (4.99)'),
('HLA-B','Phenytoin; carbamazepine; oxcarbazepine','Risk of SJS/TEN; HLA-B*15:02 Hom','0 (0)','25 (0.41)','88 (3.51)'),
('HLA-B','Phenytoin; carbamazepine; oxcarbazepine','Risk of SJS/TEN; HLA-B*15:02 Het','25 (0.41)','25 (0.41)','88 (3.51)'),
('HLA-B','Abacavir','Hypersensitivity risk; HLA-B*57:01 Hom','2 (0.03)','161 (2.62)','151 (6.03)'),
('HLA-B','Abacavir','Hypersensitivity risk; HLA-B*57:01 Het','159 (2.59)','161 (2.62)','151 (6.03)'),
('HLA-B','Allopurinol','Risk of SCAR; HLA-B*58:01 Hom','4 (0.07)','363 (5.92)','165 (6.59)'),
('HLA-B','Allopurinol','Risk of SCAR; HLA-B*58:01 Het','359 (5.85)','363 (5.92)','165 (6.59)'),
('IFNL3','Pegylated interferon alpha; ribavirin','Unfavourable response; rs12979860 Hom Alt','626 (10.35)','3175 (52.51)','1353 (54.03)'),
('IFNL3','Pegylated interferon alpha; ribavirin','Unfavourable response; rs12979860 Het','2549 (42.15)','3175 (52.51)','1353 (54.03)'),
('NUDT15','Thiopurines','Intermediate metabolizer','245 (4.05)','252 (4.17)','185 (7.39)'),
('NUDT15','Thiopurines','Poor metabolizer','5 (0.08)','252 (4.17)','185 (7.39)'),
('NUDT15','Thiopurines','Indeterminate','2 (0.03)','252 (4.17)','185 (7.39)'),
('RYR1','Potent volatile anesthetic agents; succinylcholine','Malignant hyperthermia susceptibility','2 (0.03)','2 (0.03)','0'),
('SLCO1B1','Simvastatin','Decreased function; increased myopathy risk','1616 (26.73)','1957 (32.37)','376 (15.02)'),
('SLCO1B1','Simvastatin','Poor function; high myopathy risk','341 (5.64)','1957 (32.37)','376 (15.02)'),
('TPMT','Thiopurines','Intermediate metabolizer','120 (1.98)','121 (2.0)','194 (7.75)'),
('TPMT','Thiopurines','Poor metabolizer','1 (0.02)','121 (2.0)','194 (7.75)'),
('VKORC1','Warfarin','Lower dosage requirement; rs9923231 Hom (AA)','1596 (26.39)','4395 (72.68)','1230 (49.12)'),
('VKORC1','Warfarin','Lower dosage requirement; rs9923231 Het (GA)','2799 (46.29)','4395 (72.68)','1230 (49.12)'),
]
def parse_count(x):
    m = re.match(r'\s*([0-9,]+)(?:\s*\(([0-9.]+)\))?\s*$', x)
    return (m.group(1).replace(',',''), m.group(2) or '') if m else ('','')
fields = ['source_table_row','gene','drug_context','phenotype_or_genotype','qgp_source_n','qgp_source_percent','qgp_all_group_n','qgp_all_group_percent','onekg_all_group_n','onekg_all_group_percent','source_url','unit','note']
with (DELIV / 'qatar_2022_table1_all_counts.csv').open('w', newline='') as f:
    w = csv.DictWriter(f, fieldnames=fields); w.writeheader()
    for i,(gene,drug,phenotype,src,total,one) in enumerate(table1,1):
        sn,sp=parse_count(src); tn,tp=parse_count(total); on,op=parse_count(one)
        w.writerow({'source_table_row':i,'gene':gene,'drug_context':drug,'phenotype_or_genotype':phenotype,'qgp_source_n':sn,'qgp_source_percent':sp,'qgp_all_group_n':tn,'qgp_all_group_percent':tp,'onekg_all_group_n':on,'onekg_all_group_percent':op,'source_url':'https://www.nature.com/articles/s41525-022-00281-5/tables/1','unit':'individuals; percentages are source-printed','note':'Source row retained; qgp_all_group is not a phenotype-specific numerator.'})
with (DELIV / 'qatar_2022_table1_focused.csv').open('w', newline='') as f:
    fields2 = ['source_table_row','gene','drug_context','phenotype_or_genotype','source_n','source_percent','all_group_n','all_group_percent','onekg_all_group_n','onekg_all_group_percent','denominator_qgp','denominator_1kg','unit','interpretation']
    w=csv.DictWriter(f,fieldnames=fields2); w.writeheader()
    for r in csv.DictReader(open(DELIV/'qatar_2022_table1_all_counts.csv')):
        if r['gene'] not in {'CYP2C19','VKORC1'}: continue
        w.writerow({'source_table_row':r['source_table_row'],'gene':r['gene'],'drug_context':r['drug_context'],'phenotype_or_genotype':r['phenotype_or_genotype'],'source_n':r['qgp_source_n'],'source_percent':r['qgp_source_percent'],'all_group_n':r['qgp_all_group_n'],'all_group_percent':r['qgp_all_group_percent'],'onekg_all_group_n':r['onekg_all_group_n'],'onekg_all_group_percent':r['onekg_all_group_percent'],'denominator_qgp':'6045','denominator_1kg':'2504','unit':'individuals; source-printed percentages','interpretation':'IM+PM only for CYP2C19 clopidogrel flag; RM/URM remain separate. VKORC1 AA+GA is a genotype flag, not a dose estimate.'})

# 2024 Table 2: source spelling and canonical PharmVar ID are separate.
table2=[('CYP2C19','rs4244285','rs4244285','CYP2C19*2',19.3,'resolved'),('CYP2C19','rs4986893','rs4986893','CYP2C19*3',0.4,'resolved'),('CYP2C19','rs1224856','rs12248560','CYP2C19*17',19.7,'source typo; canonical PharmVar rsID'),('CYP2C19','rs12769205','rs12769205','CYP2C19*35 / source *2/*35 label',20.5,'resolved'),('ABCB1','rs1045642','rs1045642','',55.9,'source MAF label >50; orientation unresolved'),('ABCB1','rs2032582','rs2032582','',55.5,'source MAF label >50; orientation unresolved'),('ABCB1','rs1128503','rs1128503','',55.46,'source MAF label >50; orientation unresolved'),('PON1','rs662','rs662','Q192R',38.6,'orientation unresolved in source'),('PON1','rs854560','rs854560','L55M',32.03,'orientation unresolved in source'),('P2Y12R','rs6785930','rs6785930','C34T',27.12,'source gene label P2Y12R; rsID retained'),('P2Y12R','rs6809699','rs6809699','G52T',95.94,'source MAF label >50; orientation unresolved')]
with (DELIV/'emirati_clopidogrel_2024_table2.csv').open('w',newline='') as f:
    fs=['gene','reported_rsid_source','canonical_rsid','reported_star_or_synonym','reported_maf_percent','denominator_individuals','source_table','source_identifier_status','allele_orientation_for_comparison','comparison_status','note']; w=csv.DictWriter(f,fieldnames=fs); w.writeheader()
    for gene,reported,canonical,label,maf,status in table2:
        orientation='unresolved_from_source' if 'orientation unresolved' in status or maf>50 else 'not supplied as REF/ALT by source'; comp='not used for allele-frequency comparison' if orientation!='resolved' else 'identifier resolved; source still reports MAF without AC/AN'
        w.writerow({'gene':gene,'reported_rsid_source':reported,'canonical_rsid':canonical,'reported_star_or_synonym':label,'reported_maf_percent':maf,'denominator_individuals':298,'source_table':'Table 2','source_identifier_status':status,'allele_orientation_for_comparison':orientation,'comparison_status':comp,'note':'The source calls this column MAF (%). Values above 50 are retained as printed and are not reinterpreted as a canonical minor allele.'})
print(f'wrote {len(cell_rows)} Qatar workbook cells, {len(table1)} Table 1 rows, {len(supp_rows)} DOCX table rows')
