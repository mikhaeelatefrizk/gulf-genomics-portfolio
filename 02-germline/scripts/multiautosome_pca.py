#!/usr/bin/env python3
"""Bounded Phase 3 PCA, using two deterministic windows on each of 22 autosomes."""
import argparse,concurrent.futures,csv,re,subprocess,os
from pathlib import Path
import pandas as pd
import matplotlib.pyplot as plt
BASE='https://ftp.1000genomes.ebi.ac.uk/vol1/ftp/release/20130502'
URL=lambda c:f'{BASE}/ALL.chr{c}.phase3_shapeit2_mvncall_integrated_v5b.20130502.genotypes.vcf.gz'
def run(*args,**kwargs):return subprocess.run(args,check=True,**kwargs)
def main(work,out,panel):
    work=work.resolve();out=out.resolve();panel=panel.resolve();work.mkdir(exist_ok=True,parents=True);out.mkdir(exist_ok=True,parents=True);os.chdir(work)
    if not panel.exists():run('curl','-fLsS',f'{BASE}/integrated_call_samples_v3.20130502.ALL.panel','-o',str(panel))
    head=run('bcftools','view','-h',URL(22),capture_output=True,text=True).stdout
    lengths={int(c):int(n) for c,n in re.findall(r'##contig=<ID=([0-9]+),assembly=b37,length=([0-9]+)>',head)}; assert set(range(1,23))<=set(lengths)
    def download(c):
        regions=[(int(lengths[c]*x)-200000,int(lengths[c]*x)+199999) for x in (1/3,2/3)]; reg=','.join(f'{c}:{a}-{b}' for a,b in regions); file=f'{c:02}.vcf.gz'
        if not Path(file+'.tbi').exists():
            from bounded_vcf import window_cache
            # Bound transfer size when remote HTS seeks are interrupted. The sparse file is NOT a full VCF.
            cache=work/f'{c:02}.selected.sparse.vcf.gz'
            cmd=['bcftools','view','-r',reg,'--regions-overlap','0','-m2','-M2','-v','snps','-q','0.05:minor','-Oz','-o',file]
            try:
                try:run(*cmd,URL(c))
                except subprocess.CalledProcessError:
                    window_cache(URL(c),c,regions,cache);run(*cmd,str(cache))
                run('bcftools','index','-ft',file)
            finally:
                cache.unlink(missing_ok=True);Path(str(cache)+'.tbi').unlink(missing_ok=True)
        print('Verified autosome',c,flush=True);return [(c,a,b,URL(c)) for a,b in regions]
    with concurrent.futures.ThreadPoolExecutor(max_workers=4) as ex: regions=[r for rows in ex.map(download,range(1,23)) for r in rows]
    pd.DataFrame(regions,columns=['chromosome','inclusive_start','inclusive_end','vcf_url']).to_csv(out/'windows.tsv',sep='\t',index=False)
    paths=[f'{c:02}.vcf.gz' for c in range(1,23)];run('bcftools','concat',*paths,'-Oz','-o','windows.vcf.gz')
    run('plink2','--vcf','windows.vcf.gz','--double-id','--set-all-var-ids','@:#:$r:$a','--rm-dup','exclude-all','--maf','0.05','--geno','0.02','--max-alleles','2','--make-pgen','--threads','2','--out','qc')
    run('plink2','--pfile','qc','--indep-pairwise','250kb','1','0.2','--threads','2','--out','prune')
    run('plink2','--pfile','qc','--extract','prune.prune.in','--pca','5','--threads','2','--out','structure')
    pcs=pd.read_csv('structure.eigenvec',sep='\t'); s=pd.read_csv(panel,sep='\t')[['sample','super_pop','pop']]; merged=pcs.merge(s,left_on='IID',right_on='sample',validate='one_to_one'); assert len(merged)==len(pcs)==2504
    retained=Path('prune.prune.in').read_text().splitlines(); assert len({v.split(':')[0] for v in retained})==22
    pd.DataFrame([dict(samples=len(merged),windows=len(regions),autosomes=22,post_qc=sum(1 for l in open('qc.pvar') if not l.startswith('#')),post_prune=len(retained))]).to_csv(out/'summary.tsv',sep='\t',index=False)
    (out/'pruned_snps.txt').write_text('\n'.join(retained)+'\n'); (out/'eigenvalues.txt').write_text(Path('structure.eigenval').read_text());merged[['IID','pop','super_pop','PC1','PC2','PC3','PC4','PC5']].to_csv(out/'scores.tsv',sep='\t',index=False)
    f,ax=plt.subplots(figsize=(8,5.2),layout='constrained'); colors=dict(AFR='#94432e',AMR='#657330',EAS='#844382',EUR='#286a91',SAS='#c78519')
    for pop,g in merged.groupby('super_pop'):ax.scatter(g.PC1,g.PC2,s=10,alpha=.6,lw=0,label=f'{pop}  (n={len(g)})',color=colors[pop]);
    ax.set(xlabel='PC1',ylabel='PC2',title=f'1000 Genomes Phase 3   |   {len(retained):,} LD-pruned autosomal SNPs');ax.spines[['top','right']].set_visible(False);ax.legend(frameon=False,fontsize=8);f.savefig(out/'pca.png',dpi=180);plt.close(f)
if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--work',required=True,type=Path);p.add_argument('--out',required=True,type=Path);p.add_argument('--panel',required=True,type=Path);a=p.parse_args();main(a.work,a.out,a.panel)
