from pathlib import Path
import os
import subprocess,csv
base='https://ftp.1000genomes.ebi.ac.uk/vol1/ftp/release/20130502'
keys=[('rs4244285','10',96541616,'G','A'),('rs1057910','10',96741053,'A','C'),('rs9923231','16',31107689,'C','T'),('rs4149056','12',21331549,'T','C'),('rs2108622','19',15990431,'C','T')]
p={r['sample']:r['super_pop'] for r in csv.DictReader(open(Path(os.environ.get('PGX_SOURCE_DIR',Path(__file__).resolve().parent/'source_cache'))/'1000G_panel.txt'),delimiter='\t')}
out=[]
for rs,c,pos,ref0,alt0 in keys:
 url=f'{base}/ALL.chr{c}.phase3_shapeit2_mvncall_integrated_v5b.20130502.genotypes.vcf.gz'
 s=subprocess.run(['bcftools','query','-r',f'{c}:{pos}-{pos}','-f','%CHROM\t%POS\t%ID\t%REF\t%ALT[\t%GT]\n',url],text=True,capture_output=True,check=True)
 samples=subprocess.check_output(['bcftools','query','-l',url],text=True).splitlines()
 for line in s.stdout.strip().splitlines():
  f=line.split('\t'); chrom,pp,vid,ref,alt=f[:5]; gts=f[5:]
  if str(pp)!=str(pos) or ref!=ref0 or alt!=alt0 or rs not in vid.split(';'): continue
  for pop in ['ALL','AFR','AMR','EAS','EUR','SAS']:
   idx=[i for i,x in enumerate(samples) if pop=='ALL' or p.get(x)==pop]; ac=an=0
   for i in idx:
    for a in gts[i].replace('|','/').split('/'):
     if a in {'0','1'}: an+=1; ac+=(a=='1')
   out.append({'rsid':rs,'dataset':'1000 Genomes phase 3 release 20130502','build':'GRCh37','variant_id':f'{chrom}-{pp}-{ref}-{alt}','chrom':chrom,'pos':pp,'ref':ref,'alt':alt,'population':pop,'AC':ac,'AN':an,'AF':ac/an if an else None,'source_url':url})
assert len(out)==30, 'Incomplete reference panel; refusing to publish partial results'
with open(Path(__file__).resolve().parent/'1000g_key_variants.csv','w',newline='') as fh:
 w=csv.DictWriter(fh,fieldnames=['rsid','dataset','build','variant_id','chrom','pos','ref','alt','population','AC','AN','AF','source_url']); w.writeheader(); w.writerows(out)
print('rows',len(out))
