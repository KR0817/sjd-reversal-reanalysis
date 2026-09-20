from pathlib import Path
import os
os.environ['OPENBLAS_NUM_THREADS']='4'
os.environ['OMP_NUM_THREADS']='4'
import sys,json,hashlib,time,platform
import numpy as np
import pandas as pd

ROOT=Path(__file__).resolve().parents[2]
OUT=ROOT/'outputs/publication_mixture_v1'
WORK=Path(__file__).resolve().parent
OUT.mkdir(exist_ok=True)
B=2000
SCENARIOS=['observed','balanced','nonSS']
sha=lambda p:hashlib.sha256(p.read_bytes()).hexdigest()

def unit(x):
    x=np.array(x,dtype=float,copy=True)
    x[abs(x)<=1e-10]=0
    r=np.sign(x)*pd.DataFrame(abs(x)).rank(axis=1,method='average').to_numpy()
    norms=np.linalg.norm(r,axis=1,keepdims=True)
    return np.divide(r,norms,out=np.full_like(r,np.nan),where=norms>0)

def prepare():
    assert not (OUT/'Analysis-Lock.json').exists(),'Use a new version; lock already exists'
    previous=pd.read_csv(ROOT/'outputs/publication_bootstrap_v1/artifact_index.csv')
    assert all(sha(ROOT/r.path)==r.sha256 for r in previous.itertuples())
    m=pd.read_csv(ROOT/'outputs/public_run_v4/SG_pseudobulk_samples.csv')
    dm=pd.read_csv(ROOT/'outputs/public_run_v7/donor_total_samples.csv')
    x=pd.read_csv(ROOT/'outputs/public_run_v4/SG_pseudobulk_counts.tsv.gz',sep='\t',index_col=0)
    oldtotal=pd.read_csv(ROOT/'outputs/public_run_v7/donor_total_counts.tsv.gz',sep='\t',index_col=0)
    assert x.index.is_unique and x.columns.is_unique
    assert np.isfinite(x.to_numpy()).all() and (x.to_numpy()>=0).all()
    assert (x.to_numpy()==np.floor(x.to_numpy())).all()
    donors=dm['sample'].tolist(); group=dm.cli_state.to_numpy(dtype=str)
    assert (group=='HC').sum()==5 and (group=='SjS').sum()==11
    domain=json.loads((ROOT/'outputs/publication_bootstrap_v1/gene_domains.json').read_text())['historical']
    geneidx=x.index.get_indexer(domain);assert (geneidx>=0).all()
    ctable=m.pivot(index='sample',columns='celltype_major',values='captured_cells').reindex(donors)
    common=ctable.columns[ctable.notna().all()].tolist()
    high=ctable.columns[(ctable>=20).all()].tolist()
    assert len(common)==12 and len(high)==4
    assert len(domain)==11714 and len(x)==36601
    counts=np.zeros((16,len(common),len(x)))
    full=np.zeros((16,len(x)))
    for i,d in enumerate(donors):
        rows=m[m['sample']==d]
        full[i]=x[rows.pseudobulk_id].sum(axis=1).to_numpy()
        for j,t in enumerate(common):
            row=rows[rows.celltype_major==t];assert len(row)==1
            counts[i,j]=x[row.iloc[0].pseudobulk_id].to_numpy()
    assert np.array_equal(full,oldtotal.loc[x.index,donors].to_numpy().T)
    assert np.array_equal(full.sum(axis=1),dm.total_counts.to_numpy())
    libs=counts.sum(axis=2); E=counts/libs[:,:,None]
    assert (libs>0).all() and np.max(abs(E.sum(axis=2)-1))<1e-12
    coverage=[]; data={};checks={}
    for scope,types in [('common12',common),('highcell4',high)]:
        ix=[common.index(t) for t in types]
        l=libs[:,ix];w=l/l.sum(axis=1,keepdims=True); e=E[:,ix]
        obs=np.einsum('dt,dtg->dg',w,e)
        direct=counts[:,ix].sum(axis=1)/l.sum(axis=1,keepdims=True)
        err=float(np.max(abs(obs-direct)));assert err<1e-12
        ref=.5*(w[group=='HC'].mean(axis=0)+w[group=='SjS'].mean(axis=0))
        std=np.einsum('t,dtg->dg',ref,e)
        assert np.max(abs(std.sum(axis=1)-1))<1e-12
        assert np.max(abs(obs.sum(axis=1)-1))<1e-12
        checks[scope]={'observed_direct_max_error':err,'standard_sum_max_error':float(np.max(abs(std.sum(axis=1)-1))),'types':types}
        data[scope+'_E']=e[:,:,geneidx];data[scope+'_W']=w;data[scope+'_observed']=obs[:,geneidx]
        for i,d in enumerate(donors):
            coverage.append({'scope':scope,'sample':d,'group':group[i],'retained_RNA_share':l[i].sum()/full[i].sum(),'retained_cell_fraction':ctable.loc[d,types].sum()/dm.iloc[i].captured_cells,'min_type_cells':int(ctable.loc[d,types].min()),'types':len(types)})
    rng=np.random.default_rng(20260920);draws=np.empty((B,16),dtype=int)
    hc=np.flatnonzero(group=='HC');ss=np.flatnonzero(group=='SjS')
    draws[:,:5]=rng.choice(hc,size=(B,5),replace=True);draws[:,5:]=rng.choice(ss,size=(B,11),replace=True)
    np.savez_compressed(WORK/'inputs.npz',**data,draws=draws,group=group,donors=np.array(donors),genes=np.array(domain))
    pd.DataFrame(coverage).to_csv(OUT/'donor_support_coverage.csv',index=False)
    ctable.to_csv(OUT/'donor_type_cell_counts.csv')
    pd.DataFrame([{'draw':b+1,'slot':j+1,'group':'HC' if j<5 else 'SjS','sample':donors[draws[b,j]]} for b in range(B) for j in range(16)]).to_csv(OUT/'donor_draws.csv.gz',index=False)
    paths=[Path(__file__).resolve(),WORK/'Tech-Spec.md',WORK/'inputs.npz',ROOT/'work/publication_bootstrap_v1/drug_effects.csv.gz',ROOT/'outputs/publication_bootstrap_v1/gene_domains.json',ROOT/'outputs/publication_bootstrap_v1/point_single_scores.csv',ROOT/'outputs/public_run_v4/SG_pseudobulk_counts.tsv.gz',ROOT/'outputs/public_run_v4/SG_pseudobulk_samples.csv',ROOT/'outputs/public_run_v7/donor_total_counts.tsv.gz',ROOT/'outputs/public_run_v7/donor_total_samples.csv']
    lock={'date':'2026-09-20','post_hoc':True,'attempts':B,'seed':20260920,'rng':'NumPy default_rng PCG64','donors':donors,'groups':group.tolist(),'scope_types':{'common12':common,'highcell4':high},'scenarios':SCENARIOS,'genes':domain,'effect_scale':'Equal-donor mean CPM difference SjS minus symptomatic nonSS; not logFC','reference_reestimated_each_draw':True,'disease_zero_tolerance_CPM':1e-10,'pair_alpha':.5,'source_hashes':{p.relative_to(ROOT).as_posix():sha(p) for p in paths},'previous_artifacts_verified':len(previous),'checks':checks,'bootstrap_failures':'No replacement; >5% unavailable is diagnostic-only'}
    (OUT/'Analysis-Lock.json').write_text(json.dumps(lock,indent=2)+'\n')
    print(json.dumps({'phase':'prepared','scope_types':lock['scope_types'],'checks':checks,'previous_artifacts_verified':len(previous)}),flush=True)

def effects(z,scope,hweights,sweights):
    e=z[scope+'_E'];w=z[scope+'_W'];obs=z[scope+'_observed']
    eh=(hweights@e.reshape(16,-1)).reshape(-1,e.shape[1],e.shape[2])
    es=(sweights@e.reshape(16,-1)).reshape(-1,e.shape[1],e.shape[2])
    wh=hweights@w;ws=sweights@w
    return np.stack([(sweights-hweights)@obs,np.einsum('bt,btg->bg',.5*(wh+ws),es-eh),np.einsum('bt,btg->bg',wh,es-eh)],axis=1)*1e6

def rank(x):return pd.DataFrame(x).rank(axis=1,method='average').to_numpy()
def compare(x,y,bg):
    a=x[:,bg];b=y[:,bg];ra=rank(a);rb=rank(b);ca=ra-ra.mean(axis=1,keepdims=True);cb=rb-rb.mean(axis=1,keepdims=True)
    topa=np.argsort(-a,axis=1,kind='stable')[:,:46];topb=np.argsort(-b,axis=1,kind='stable')[:,:46]
    return {'spearman_rho':np.sum(ca*cb,axis=1)/np.sqrt(np.sum(ca*ca,axis=1)*np.sum(cb*cb,axis=1)), 'top46_overlap_n':np.array([len(np.intersect1d(q,r)) for q,r in zip(topa,topb)]),'median_absolute_rank_shift':np.median(abs(ra-rb),axis=1),'median_absolute_score_shift':np.median(abs(a-b),axis=1)}

def run():
    start=time.time();lock=json.loads((OUT/'Analysis-Lock.json').read_text())
    for p,h in lock['source_hashes'].items():assert sha(ROOT/p)==h,p
    z=np.load(WORK/'inputs.npz');group=z['group'];draws=z['draws'];genes=z['genes']
    drugs=pd.read_csv(ROOT/'work/publication_bootstrap_v1/drug_effects.csv.gz',index_col=0).loc[genes]
    drugs=drugs[sorted(drugs.columns,key=int)]
    pids=drugs.columns.astype(int).to_numpy();assert np.all(np.diff(pids)>0)
    bg=np.flatnonzero(~np.isin(pids,[100,137,316]));pa=int(np.flatnonzero(pids==137)[0]);assert len(bg)==458
    u=unit(drugs.to_numpy().T);den=np.sqrt(2+2*(u@u[pa]));assert (den>1e-10).all()
    pd.DataFrame({'profile':pids,'c_with_PA':u@u[pa],'pair_denominator':den}).to_csv(OUT/'fixed_drug_geometry.csv',index=False)
    scopes=list(lock['scope_types']);views=[s+'_'+t for s in scopes for t in SCENARIOS]
    hp=(group=='HC')[None,:]/5;sp=(group=='SjS')[None,:]/11
    pe=np.concatenate([effects(z,s,hp,sp) for s in scopes],axis=1)[0]
    point=-(unit(pe)@u.T)
    scores=np.full((B,6,len(pids)),np.nan);diagnostic=[]
    pd.DataFrame(pe.T,index=genes,columns=views).to_csv(OUT/'point_CPM_contrasts.csv.gz',index_label='gene')
    for lo in range(0,B,40):
        ids=draws[lo:lo+40];n=len(ids)
        hw=np.stack([np.bincount(d[:5],minlength=16)/5 for d in ids]);sw=np.stack([np.bincount(d[5:],minlength=16)/11 for d in ids])
        es=np.concatenate([effects(z,s,hw,sw) for s in scopes],axis=1)
        scores[lo:lo+n]=-(unit(es.reshape(-1,len(genes)))@u.T).reshape(n,6,-1)
        if lo==0:pd.DataFrame(es[0].T,index=genes,columns=views).to_csv(OUT/'draw1_CPM_contrasts.csv.gz',index_label='gene')
        for b in range(n):diagnostic.append({'draw':lo+b+1,'all_six_views_finite':bool(np.isfinite(scores[lo+b]).all()),'unique_HC':len(np.unique(ids[b,:5])),'unique_SjS':len(np.unique(ids[b,5:]))})
        if lo%400==0:print('Scored',lo+n,'of',B,'elapsed_seconds',round(time.time()-start,1),flush=True)
    np.savez_compressed(OUT/'scenario_scores.npz',scores=scores,point=point,profiles=pids,views=np.array(views),pair_denominator=den)
    pd.DataFrame(diagnostic).to_csv(OUT/'bootstrap_diagnostics.csv',index=False)
    failures=int((~np.isfinite(scores).all(axis=(1,2))).sum());assert failures==0,'Summaries require explicit invalid handling if new failures occur'
    def summarize(a,p):
        valid=np.asarray(a)[np.isfinite(a)];q=np.quantile(valid,[.025,.5,.975],method='linear')
        return {'point':float(p),'lower95':q[0],'median':q[1],'upper95':q[2],'n_valid':len(valid),'n_attempts':B}
    def transforms(a):
        pair=(a+a[...,pa,None])/den
        return {'single':a,'pair':pair,'pair_minus_best':pair-np.maximum(a,a[...,pa,None])}
    bt=transforms(scores);pt=transforms(point)
    rows=[];candidates=[];metrics=[];mdraw=[];shifts=[]
    def percentile(a,j):
        delta=a[...,j,None]-a[...,bg]
        return ((delta>1e-10).sum(axis=-1)+.5*(abs(delta)<=1e-10).sum(axis=-1))/len(bg)
    for vi,v in enumerate(views):
        for measure in bt:
            for j,pid in enumerate(pids):
                r={'view':v,'measure':measure,'profile':pid,**summarize(bt[measure][:,vi,j],pt[measure][vi,j])};rows.append(r)
                if pid in [100,316,137]:candidates.append(r)
            if measure in ['single','pair']:
                for pid in [100,316]:
                    j=int(np.flatnonzero(pids==pid)[0]);candidates.append({'view':v,'measure':measure+'_percentile','profile':pid,**summarize(percentile(bt[measure][:,vi],j),percentile(pt[measure][vi],j))})
        if vi%3==0:continue
        oi=vi-vi%3
        for measure in ['single','pair']:
            mm=compare(bt[measure][:,oi],bt[measure][:,vi],bg);mp=compare(pt[measure][None,oi],pt[measure][None,vi],bg)
            for key,a in mm.items():
                metrics.append({'observed':views[oi],'standardized':v,'measure':measure,'metric':key,**summarize(a,mp[key][0])})
                mdraw.extend({'draw':b+1,'standardized':v,'measure':measure,'metric':key,'value':float(a[b])} for b in range(B))
            for pid in [100,316]:
                j=int(np.flatnonzero(pids==pid)[0]);delta=percentile(bt[measure][:,vi],j)-percentile(bt[measure][:,oi],j);pp=percentile(pt[measure][vi],j)-percentile(pt[measure][oi],j)
                shifts.append({'standardized':v,'measure':measure,'profile':pid,**summarize(delta,pp)})
    pd.DataFrame(rows).to_csv(OUT/'full_library_score_intervals.csv',index=False)
    pd.DataFrame(candidates).to_csv(OUT/'candidate_intervals.csv',index=False)
    pd.DataFrame(metrics).to_csv(OUT/'comparison_intervals.csv',index=False)
    pd.DataFrame(mdraw).to_csv(OUT/'comparison_draws.csv.gz',index=False)
    pd.DataFrame(shifts).to_csv(OUT/'candidate_percentile_changes.csv',index=False)
    pp=[];bridge=[];old=pd.read_csv(ROOT/'outputs/publication_bootstrap_v1/point_single_scores.csv')
    old=old[old.view=='total16'].set_index('profile').single.reindex(pids).to_numpy()
    for vi,v in enumerate(views):
        for measure in pt:
            a=pt[measure][vi];br=pd.Series(a[bg]).rank(ascending=False).to_numpy();rmap=dict(zip(pids[bg],br))
            pp.extend({'view':v,'measure':measure,'profile':pid,'score':a[j],'background_rank':rmap.get(pid,np.nan),'candidate_percentile':float(percentile(a,j)) if pid in [100,316] and measure!='pair_minus_best' else np.nan} for j,pid in enumerate(pids))
        if vi%3==0:
            for key,val in compare(old[None,:],point[None,vi],bg).items():bridge.append({'view':v,'comparison':'historical_total16_QL_vs_observed_CPM_point_only','metric':key,'value':float(val[0])})
    pd.DataFrame(pp).to_csv(OUT/'point_scores_and_ranks.csv',index=False)
    pd.DataFrame(bridge).to_csv(OUT/'effect_scale_bridge.csv',index=False)
    refs=[]
    for scope,types in lock['scope_types'].items():
        w=z[scope+'_W'];hc=w[group=='HC'].mean(axis=0);ss=w[group=='SjS'].mean(axis=0)
        refs.extend({'scope':scope,'type':t,'observed_nonSS_mean':hc[j],'observed_SjS_mean':ss[j],'balanced_reference':(hc[j]+ss[j])/2,'nonSS_reference':hc[j]} for j,t in enumerate(types))
    pd.DataFrame(refs).to_csv(OUT/'reference_shares.csv',index=False)
    status={'status':'COMPUTED_PENDING_INDEPENDENT_REVIEW','attempts':B,'invalid_draws':failures,'views':views,'genes':len(genes),'profiles':len(pids),'seconds':time.time()-start,'python':sys.version,'numpy':np.__version__,'pandas':pd.__version__,'platform':platform.platform(),'limits':'Conditional finite mixture scenarios; no causal contribution or corrected edgeR effect; no wet experiments'}
    (OUT/'production_status.json').write_text(json.dumps(status,indent=2)+'\n');print(json.dumps(status),flush=True)

if __name__=='__main__':
    if sys.argv[1]=='prepare':prepare()
    elif sys.argv[1]=='run':run()
    else:raise ValueError('Use prepare or run')
