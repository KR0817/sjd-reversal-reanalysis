from pathlib import Path
import json
import numpy as np
import pandas as pd

ROOT=Path(__file__).resolve().parents[2]
OUT=ROOT/'outputs/publication_bootstrap_v1'
WORK=ROOT/'work/publication_bootstrap_v1'
DOMAINS=json.loads((OUT/'gene_domains.json').read_text())
drug=pd.read_csv(WORK/'drug_effects.csv.gz',index_col=0)
profiles=drug.columns.astype(int).to_numpy()
bg=np.flatnonzero(~np.isin(profiles,[100,137,316]))
assert len(bg)==458
pa=int(np.flatnonzero(profiles==137)[0])

def unit(x):
    x=np.array(x,dtype=float,copy=True);x[abs(x)<=1e-10]=0
    v=np.sign(x)*pd.DataFrame(abs(x)).rank(axis=0,method='average').to_numpy()/(x.shape[0]+1)
    return v/np.linalg.norm(v,axis=0)

den={}
geometry=[]
for name,genes in DOMAINS.items():
    u=unit(drug.loc[genes].to_numpy())
    c=u.T@u[:,pa]
    den[name]=np.sqrt(2+2*c)
    assert (den[name]>1e-10).all()
    geometry.extend({'domain':name,'genes':len(genes),'profile':int(pid),'c_with_PA':float(c[i]),'pair_denominator':float(den[name][i])} for i,pid in enumerate(profiles))
pd.DataFrame(geometry).to_csv(OUT/'fixed_drug_geometry.csv',index=False)

point=pd.read_csv(OUT/'point_single_scores.csv')
views=point.view.unique().tolist()
view_domain=point.groupby('view').domain.first().to_dict()
singles={v:point[point.view==v].set_index('profile').single.reindex(profiles).to_numpy() for v in views}
raw=pd.read_csv(OUT/'bootstrap_single_scores.csv.gz')
B=2000
boot={v:raw[raw.view==v].pivot(index='draw',columns='profile',values='single').reindex(index=range(1,B+1),columns=profiles).to_numpy() for v in views}
del raw

def scores(s,domain):
    a=s[...,pa,None]
    pair=(s+a)/den[domain]
    best=np.maximum(s,a)
    linear=(s+a)/2
    return {'single':s,'pair':pair,'best_single':best,'pair_minus_best':pair-best,'linear_midpoint':linear,'normalization_gain':pair-linear}

def percentile(values,bgvalues):
    delta=values[...,None]-bgvalues
    return ((delta>1e-10).sum(axis=-1)+.5*(abs(delta)<=1e-10).sum(axis=-1))/len(bg)

def summary(x,pointvalue):
    x=np.asarray(x);x=x[np.isfinite(x)]
    q=np.quantile(x,[.025,.5,.975],method='linear') if len(x) else [np.nan]*3
    return {'point':float(pointvalue),'n_valid':len(x),'n_attempts':B,'lower95':q[0],'bootstrap_median':q[1],'upper95':q[2], 'interval_status':'CONDITIONAL_PERCENTILE' if len(x)>=.95*B else 'DIAGNOSTIC_HIGH_FAILURE'}

allrows=[];candidate=[];pointrows=[];metricdraw=[]
pointsets={};bootsets={}
for v in views:
    pointsets[v]=scores(singles[v],view_domain[v]);bootsets[v]=scores(boot[v],view_domain[v])
    valid=np.isfinite(boot[v]).all(axis=1)
    for measure,z in bootsets[v].items():
        p=pointsets[v][measure]
        for j,pid in enumerate(profiles):
            record={'view':v,'domain':view_domain[v],'genes':len(DOMAINS[view_domain[v]]),'profile':int(pid),'measure':measure,**summary(z[:,j],p[j])}
            allrows.append(record)
            pointrows.append({k:record[k] for k in ['view','domain','genes','profile','measure','point']})
            if pid in [100,316,137]:candidate.append(record.copy())
        if measure not in ['single','pair']:continue
        zb=z[:,bg];pb=p[bg]
        ranks=pd.DataFrame(zb).rank(axis=1,ascending=False,method='average',na_option='keep').to_numpy(copy=True)
        ranks[~valid,:]=np.nan
        prank=pd.Series(pb).rank(ascending=False,method='average').to_numpy()
        # Profiles are numerically sorted; stable sort resolves exact boundary ties.
        top=np.zeros(zb.shape,dtype=float)
        top[np.arange(B)[:,None],np.argsort(-zb,axis=1,kind='stable')[:,:46]]=1
        top[~valid,:]=np.nan
        for k,j in enumerate(bg):
            allrows.append({'view':v,'domain':view_domain[v],'genes':len(DOMAINS[view_domain[v]]),'profile':int(profiles[j]),'measure':measure+'_background_rank',**summary(ranks[:,k],prank[k]),'top46_fraction_valid_draws':float(np.nanmean(top[:,k]))})
        for pid in [100,316]:
            j=int(np.flatnonzero(profiles==pid)[0]);frac=percentile(z[:,j],zb);frac[~valid]=np.nan
            rec={'view':v,'domain':view_domain[v],'genes':len(DOMAINS[view_domain[v]]),'profile':pid,'measure':measure+'_background_percentile',**summary(frac,percentile(p[j],pb))}
            # This is insertion into the 458-compound background, not replacement of one background.
            rank=1+((zb>z[:,j,None])|((zb==z[:,j,None])&(profiles[bg][None,:]<pid))).sum(axis=1)
            rec['candidate_top46_of459_fraction_valid_draws']=float((rank[valid]<=46).mean())
            candidate.append(rec);allrows.append(rec.copy())
            metricdraw.extend({'draw':b+1,'view':v,'profile':pid,'metric':measure+'_background_percentile','value':frac[b]} for b in range(B))
pd.DataFrame(allrows).to_csv(OUT/'full_library_bootstrap_summary.csv',index=False)
pd.DataFrame(candidate).to_csv(OUT/'candidate_bootstrap_summary.csv',index=False)
pd.DataFrame(pointrows).to_csv(OUT/'point_scores_and_baselines.csv',index=False)
pd.DataFrame(metricdraw).to_csv(OUT/'candidate_percentile_draws.csv.gz',index=False)

def compare(x,y):
    ok=np.isfinite(x).all(axis=1)&np.isfinite(y).all(axis=1)
    rx=pd.DataFrame(x).rank(axis=1,method='average').to_numpy();ry=pd.DataFrame(y).rank(axis=1,method='average').to_numpy()
    cx=rx-np.mean(rx,axis=1,keepdims=True);cy=ry-np.mean(ry,axis=1,keepdims=True)
    rho=(cx*cy).sum(axis=1)/np.sqrt((cx*cx).sum(axis=1)*(cy*cy).sum(axis=1))
    tx=np.argsort(-x,axis=1,kind='stable')[:,:46];ty=np.argsort(-y,axis=1,kind='stable')[:,:46]
    overlap=np.array([len(np.intersect1d(a,b)) for a,b in zip(tx,ty)],dtype=float)
    sx=np.where(abs(x)<=1e-10,0,np.sign(x));sy=np.where(abs(y)<=1e-10,0,np.sign(y))
    result={'spearman_rho':rho,'top46_overlap_n':overlap,'median_absolute_rank_shift':np.median(abs(rx-ry),axis=1),'sign_disagreement_fraction':np.mean(sx!=sy,axis=1),'median_absolute_score_shift':np.median(abs(x-y),axis=1)}
    for a in result.values():a[~ok]=np.nan
    return result

contrasts=[('bulk_external','bulk','external'),('bulk_total16','bulk','total16'),('matched_total15_Ductal','total_Ductal15','Ductal'),('matched_total16_Serous','total16_serous','Serous')]
comps=[];cdraw=[]
for label,a,b in contrasts:
    assert view_domain[a]==view_domain[b]
    for measure in ['single','pair']:
        z=compare(bootsets[a][measure][:,bg],bootsets[b][measure][:,bg])
        p=compare(pointsets[a][measure][None,bg],pointsets[b][measure][None,bg])
        for key,values in z.items():
            comps.append({'comparison':label,'left':a,'right':b,'domain':view_domain[a],'measure':measure,'metric':key,**summary(values,p[key][0])})
            cdraw.extend({'draw':i+1,'comparison':label,'measure':measure,'metric':key,'value':values[i]} for i in range(B))
pd.DataFrame(comps).to_csv(OUT/'transferability_intervals.csv',index=False)
pd.DataFrame(cdraw).to_csv(OUT/'transferability_draws.csv.gz',index=False)

baseline=[]
for v in views:
    for pid in [100,316]:
        j=int(np.flatnonzero(profiles==pid)[0]);delta=bootsets[v]['pair_minus_best'][:,j];valid=np.isfinite(delta)
        baseline.append({'view':v,'profile':pid,**summary(delta,pointsets[v]['pair_minus_best'][j]),'fraction_pair_above_best_single':float(np.mean(delta[valid]>1e-10)),'fraction_pair_below_best_single':float(np.mean(delta[valid]<-1e-10))})
pd.DataFrame(baseline).to_csv(OUT/'candidate_pair_vs_best_single.csv',index=False)

alltype=pd.read_csv(OUT/'all_type_point_single_scores.csv');rows=[];alltype_scores=[]
globalsets={}
for context in alltype.context.unique():
    s=alltype[alltype.context==context].set_index('profile').single.reindex(profiles).to_numpy()
    globalsets[context]=scores(s,'all_types')
    for measure in ['single','pair']:
        for j,pid in enumerate(profiles):alltype_scores.append({'context':context,'profile':int(pid),'measure':measure,'score':globalsets[context][measure][j]})
for context in globalsets:
    for reference in ['bulk','total16']:
        for measure in ['single','pair']:
            comp=compare(globalsets[reference][measure][None,bg],globalsets[context][measure][None,bg])
            rows.append({'reference':reference,'context':context,'measure':measure,'genes':1255,**{k:float(v[0]) for k,v in comp.items()}})
pd.DataFrame(rows).to_csv(OUT/'all_type_common_domain_descriptive.csv',index=False)
pd.DataFrame(alltype_scores).to_csv(OUT/'all_type_common_domain_scores.csv',index=False)
print(pd.DataFrame(comps).query("metric in ['spearman_rho','top46_overlap_n']")[['comparison','measure','metric','point','lower95','upper95','n_valid']].to_string(index=False))
print(pd.DataFrame(baseline).to_string(index=False))
