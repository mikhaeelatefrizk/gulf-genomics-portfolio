#!/usr/bin/env python3
"""Follow VALIDATION_DESIGN.md. Writes aggregate statistics only."""
from pathlib import Path
import argparse, json
import numpy as np
import pandas as pd
import cellxgene_census as cx
import scanpy as sc
from sklearn.preprocessing import StandardScaler
from sklearn.linear_model import LogisticRegression
from sklearn.metrics import confusion_matrix
from run_pilot import DATASET_ID, CENSUS_VERSION, LABELS, MARKERS, evaluate, choose_temperature, _softmax

SEED=928317


def load():
    rng=np.random.default_rng(SEED)
    with cx.open_soma(census_version=CENSUS_VERSION) as census:
        obs=cx.get_obs(census,'homo_sapiens',value_filter=f'dataset_id == {DATASET_ID!r} and is_primary_data == True and cell_type in {LABELS!r}',column_names=['soma_joinid','donor_id','cell_type'])
        obs['donor_id']=obs.donor_id.astype(str); obs['cell_type']=obs.cell_type.astype(str)
        counts=obs.groupby(['donor_id','cell_type']).size().unstack(fill_value=0)
        eligible=sorted(counts.loc[(counts[LABELS]>0).all(axis=1)].index)
        prior=eligible.copy(); np.random.default_rng(20261213).shuffle(prior)
        excluded=set(prior[:48]); remaining=np.array([d for d in eligible if d not in excluded]); rng.shuffle(remaining)
        members=remaining[:100]; assert len(set(members))==100 and not excluded.intersection(members)
        fold={d:i//20 for i,d in enumerate(members)}
        obs=obs[obs.donor_id.isin(members)].sort_values('soma_joinid').copy()
        obs['rand']=rng.random(len(obs)); obs=obs.sort_values('rand').groupby(['donor_id','cell_type'],sort=False).head(12)
        ids=sorted(map(int,obs.soma_joinid)); assert len(ids)==len(set(ids)); obs=obs.set_index('soma_joinid')
        var=cx.get_var(census,'homo_sapiens',value_filter=f'feature_name in {sorted(set(MARKERS))!r}',column_names=['feature_id','feature_name']).drop_duplicates('feature_name')
        assert set(var.feature_name)==set(MARKERS)
        Xs=[]; ys=[]; ds=[]; names=None
        for start in range(0,len(ids),600):
            group=ids[start:start+600]
            a=cx.get_anndata(census,'homo_sapiens',obs_coords=group,var_value_filter=f'feature_id in {var.feature_id.tolist()!r}',obs_column_names=['soma_joinid','cell_type','donor_id'],var_column_names=['feature_id'])
            resolved=a.obs['soma_joinid'].astype(int).tolist(); assert set(resolved)==set(group) and len(resolved)==len(group)
            meta=obs.loc[resolved]; assert np.array_equal(meta.donor_id.astype(str).values,a.obs.donor_id.astype(str).values) and np.array_equal(meta.cell_type.astype(str).values,a.obs.cell_type.astype(str).values)
            current=a.var.feature_id.tolist(); names=names or current; assert current==names
            a.X=a.X.astype(np.float32); sc.pp.normalize_total(a,target_sum=1e4); sc.pp.log1p(a)
            Xs.append(a.X.toarray()); ys.extend(meta.cell_type); ds.extend(meta.donor_id)
            print(f'Retrieved {min(start+600,len(ids))}/{len(ids)} cells',flush=True)
    d=np.array(ds); return np.vstack(Xs),np.array(ys),d,np.array([fold[x] for x in d])


def main(out):
    out.mkdir(parents=True,exist_ok=True); X,y,d,block=load(); classes=np.array(sorted(LABELS)); models=['prior','uncalibrated','temperature_scaled']; probs={k:np.full((len(y),len(classes)),np.nan) for k in models}; folds=[]
    for i in range(5):
        t=block==i; c=block==((i+1)%5); tr=~(t|c)
        assert len(set(d[t]))==20 and set(d[t]).isdisjoint(set(d[tr])|set(d[c])) and set(d[tr]).isdisjoint(d[c]); assert set(y[tr])==set(classes)
        scale=StandardScaler().fit(X[tr]); clf=LogisticRegression(solver='lbfgs',max_iter=1000,random_state=SEED).fit(scale.transform(X[tr]),y[tr]); assert np.array_equal(clf.classes_,classes)
        temp=choose_temperature(clf.decision_function(scale.transform(X[c])),y[c],classes)
        z=clf.decision_function(scale.transform(X[t])); probs['prior'][t]=np.array([(y[tr]==k).mean() for k in classes]); probs['uncalibrated'][t]=_softmax(z); probs['temperature_scaled'][t]=_softmax(z,temp)
        for k,p in probs.items(): folds.append(dict(fold=i+1,model=k,temperature=temp if k=='temperature_scaled' else 1.0,**evaluate(y[t],p[t],classes)))
    assert all(np.isfinite(p).all() and np.allclose(p.sum(1),1) for p in probs.values())
    pd.DataFrame(folds).to_csv(out/'fold_metrics.csv',index=False)
    bins=[]; conf=[]; metrics=[]; abst=[]
    for k,p in probs.items():
        pred=classes[p.argmax(1)]; certainty=p.max(1); correct=pred==y; metrics.append(dict(model=k,**evaluate(y,p,classes)))
        for j in range(10):
            m=(certainty>=j/10)&((certainty<(j+1)/10) if j<9 else (certainty<=1)); bins.append(dict(model=k,bin_low=j/10,bin_high=(j+1)/10,n=m.sum(),mean_confidence=certainty[m].mean() if m.any() else None,accuracy=correct[m].mean() if m.any() else None))
        mat=confusion_matrix(y,pred,labels=classes)
        for a,source in enumerate(classes):
            for b,dest in enumerate(classes): conf.append(dict(model=k,reference_label=source,predicted_label=dest,n=mat[a,b],fraction_within_reference=mat[a,b]/mat[a].sum()))
        kept=certainty>=.95; abst.append(dict(model=k,threshold=.95,accepted=kept.sum(),total=len(y),coverage=kept.mean(),error_fraction_of_accepted=1-correct[kept].mean() if kept.any() else None))
    for rows,fn in [(metrics,'pooled_metrics'),(bins,'reliability_bins'),(conf,'confusion'),(abst,'selective_risk')]: pd.DataFrame(rows).to_csv(out/f'{fn}.csv',index=False)
    truth=np.searchsorted(classes,y); eps=np.finfo(float).eps
    loss=lambda p:-np.log(np.clip(p[np.arange(len(y)),truth],eps,1))
    diff=loss(probs['temperature_scaled'])-loss(probs['uncalibrated']); groups=pd.DataFrame({'d':d,'delta':diff}).groupby('d').delta.agg(['sum','count']); rng=np.random.default_rng(SEED+1); idx=rng.integers(0,len(groups),size=(2000,len(groups))); boot=groups['sum'].values[idx].sum(axis=1)/groups['count'].values[idx].sum(axis=1)
    info=dict(seed=SEED,census_release=CENSUS_VERSION,dataset_uuid=DATASET_ID,n_donors=len(set(d)),n_cells=len(y),n_markers=X.shape[1],independent_of_pilot_donors=True,n_folds=5,cal_minus_uncal_log_loss=float(diff.mean()),donor_bootstrap_95pct=np.quantile(boot,[.025,.975]).tolist(),n_boot=2000,threshold=.95); (out/'primary.json').write_text(json.dumps(info,indent=2)+'\n'); print(info,flush=True)
    import matplotlib; matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    f,axes=plt.subplots(1,2,figsize=(10,4.6),layout='constrained'); tbl=pd.DataFrame(bins); ax=axes[0]; ax.plot([.2,1],[.2,1],color='#92969a',ls='--',lw=1)
    for k,label,color,marker in [('uncalibrated','Uncalibrated','#9e4b2e','o'),('temperature_scaled','Temperature-scaled','#076c76','s')]:
        s=tbl[(tbl.model==k)&(tbl.n>0)]; ax.scatter(s.mean_confidence,s.accuracy,s=18+2*np.sqrt(s.n),alpha=.75,c=color,marker=marker,label=label)
    ax.set(xlabel='Mean confidence in bin',ylabel='Fraction correct',title='Calibration across test donors',xlim=(.2,1.03),ylim=(0,1.04)); ax.legend(frameon=False,fontsize=9,loc='lower right'); ax=axes[1]; pt=pd.DataFrame(folds).pivot(index='fold',columns='model',values='log_loss'); v=pt.temperature_scaled-pt.uncalibrated; ax.bar(v.index,v.values,color=['#076c76' if x<0 else '#9e4b2e' for x in v]); ax.axhline(0,color='#333',lw=.8);ax.set(xticks=v.index,xlabel='Held-out donor fold',ylabel='Log loss: scaled minus unscaled',title='Does scaling help across folds?');
    for a in axes: a.spines[['top','right']].set_visible(False)
    f.suptitle(f'OneK1K  /  {len(set(d))} held-out donors across five folds',fontweight='bold'); f.savefig(out/'calibration.png',dpi=180);plt.close(f)


if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--outdir',type=Path,default=Path(__file__).resolve().parent/'validation');main(p.parse_args().outdir)
