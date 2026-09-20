import os
os.environ['OPENBLAS_NUM_THREADS']='4'
os.environ['OMP_NUM_THREADS']='4'
from pathlib import Path
import json,hashlib,itertools,sys,platform
import numpy as np
import pandas as pd
ROOT=Path(__file__).resolve().parents[2];W=ROOT/'work/publication_axis_v1';O=ROOT/'outputs/publication_axis_v1';O.mkdir(exist_ok=True)
TOL=1e-10
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def savejson(p,x):p.write_text(json.dumps(x,indent=2,ensure_ascii=False,allow_nan=False),encoding='utf-8')
def binary(name):
 m=json.loads((W/f'{name}.json').read_text());return np.fromfile(W/f'{name}.bin',dtype='<f8').reshape(m['dim'],order='F'),m
def unit(x):
 x=x.copy();x[np.abs(x)<=TOL]=0
 z=np.sign(x)*pd.DataFrame(np.abs(x)).rank(axis=1,method='average').to_numpy();n=np.linalg.norm(z,axis=1)
 assert np.all(n>TOL);return z/n[:,None]
def safe_norm(v):
 assert np.max(np.abs(v))<=1+TOL
 n=np.sqrt(np.maximum(0,1-np.clip(v,-1,1)**2));return np.where(n>TOL,n,np.nan)
drug=pd.read_csv(ROOT/'work/publication_bootstrap_v1/drug_effects.csv.gz',index_col=0)
ids=np.array(sorted(map(int,drug.columns)));drug=drug[[str(x) for x in ids]];bg=~np.isin(ids,[100,316,137]);pa=int(np.where(ids==137)[0][0]);cands=[int(np.where(ids==x)[0][0]) for x in [100,316]]
views=json.loads((W/'views.json').read_text());domains=json.loads((W/'domains.json').read_text())
boot,bm=binary('bootstrap');order=[bm['dimnames']['profile'].index(str(x)) for x in ids];boot=boot[:,:,order]
base=pd.read_csv(ROOT/'outputs/publication_bootstrap_v1/point_single_scores.csv')
prior=[]
for folder in ['publication_bootstrap_v1','publication_mixture_v1']:
 t=pd.read_csv(ROOT/f'outputs/{folder}/artifact_index.csv');bad=[]
 for r in t.itertuples():
  p=ROOT/r.path
  if not p.exists() or sha(p)!=r.sha256:bad.append(r.path)
 assert not bad,(folder,bad);prior.append({'index':folder,'checked':len(t),'mismatches':bad})
assignments={};labelmeta={}
for name,total,den_expected in [('bulk',20020,56/13),('external',35,12/7)]:
 m=pd.read_csv(W/f'{name}_meta.csv');y=m.group.isin(['pSS','SS']).to_numpy(dtype=int);batches=m.batch.to_numpy();parts=[]
 for b in np.unique(batches):
  ix=np.where(batches==b)[0];parts.append(list(itertools.combinations(ix,int(y[ix].sum()))))
 ys=np.zeros((total,len(y)),dtype=np.uint8)
 for i,choice in enumerate(itertools.product(*parts)):ys[i,list(itertools.chain.from_iterable(choice))]=1
 assert i+1==total and len(np.unique(ys,axis=0))==total
 r=ys.astype(float)
 for b in np.unique(batches):
  ix=np.where(batches==b)[0];assert np.all(ys[:,ix].sum(1)==y[ix].sum());r[:,ix]-=r[:,ix].mean(1)[:,None]
 den=(r*r).sum(1);assert np.max(np.abs(den-den_expected))<1e-12
 identity=np.where(np.all(ys==y,axis=1))[0];assert len(identity)==1
 tab=pd.DataFrame(ys,columns=m.sample_id);tab.insert(0,'label_id',np.arange(total));tab.to_csv(O/f'{name}_assignments.csv.gz',index=False)
 assignments[name]=(ys,r/den[:,None]);labelmeta[name]={'N':total,'identity_index':int(identity[0]),'FWL_denominator':den_expected,'sample_ids':m.sample_id.tolist()}
sources=[ROOT/'work/publication_bootstrap_v1/bootstrap_inputs.rds',ROOT/'outputs/publication_bootstrap_v1/bootstrap_single_scores.rds',ROOT/'work/publication_bootstrap_v1/drug_effects.csv.gz',W/'Tech-Spec.md',W/'export_inputs.R',W/'analyze.py']+list(W.glob('*.bin'))+list(W.glob('point_*.csv'))+list(O.glob('*assignments*'))
savejson(O/'Analysis-Lock.json',{'stage':'LOCKED_BEFORE_AXIS_SCORING','date':'2026-09-20','spec_sha256':sha(W/'Tech-Spec.md'),'threshold':TOL,'label_spaces':labelmeta,'sources':[{'path':str(p.relative_to(ROOT)).replace('\\','/'),'sha256':sha(p)} for p in sources],'prior_hash_checks':prior,'BH_family_size':32,'bootstrap_source':'binary doubles exported from original RDS','provenance':'Existing public observations; post-hoc deterministic projections and exhaustive conditional label allocations'})
print('Lock saved; sources and preceding outputs verified',flush=True)
geom={};axes=[];loads=[]
for name,genes in domains.items():
 p=unit(drug.loc[genes].to_numpy().T);m=p[bg].mean(0);mn=np.linalg.norm(m);assert mn>TOL;g=m/mn;b=p@g
 den=np.linalg.norm(p+p[pa],axis=1);assert np.min(den)>TOL;bp=(b+b[pa])/den
 geom[name]=(p,g,mn,b,den,bp)
 axes.append({'domain':name,'genes':len(genes),'centroid_norm':mn,'backgrounds':int(bg.sum()),'min_single_residual_norm':float(np.nanmin(safe_norm(b))),'min_pair_residual_norm':float(np.nanmin(safe_norm(bp)))})
 for k in range(len(ids)):loads.append({'domain':name,'profile':int(ids[k]),'background':bool(bg[k]),'loading':b[k],'pair_loading':bp[k],'pair_norm':den[k],'single_residual_norm':safe_norm(b)[k],'pair_residual_norm':safe_norm(bp)[k]})
 np.savez(O/f'{name}_geometry.npz',profiles=ids,genes=np.array(genes,dtype=str),directions=p,axis=g,centroid_norm=mn)
pd.DataFrame(axes).to_csv(O/'axis_geometry.csv',index=False);pd.DataFrame(loads).to_csv(O/'profile_axis_loadings.csv',index=False)
def transform(s,domain):
 p,g,mn,b,den,bp=geom[domain];q=s[:,bg].mean(1)/mn;dn=safe_norm(q)
 out={}
 for kind,full,bl in [('single',s,b),('pair',(s+s[:,pa,None])/den,bp)]:
  ax=q[:,None]*bl;rem=full-ax;res=rem/(dn[:,None]*safe_norm(bl))
  out[kind]=(full,ax,rem,res)
 return q,dn,out
def pct(x,k):
 dif=x[:,bg]-x[:,k,None];return ((dif < -TOL).sum(1)+.5*(np.abs(dif)<=TOL).sum(1))/bg.sum()
def rank_metrics(a,b):
 x=pd.DataFrame(a[:,bg]).rank(axis=1).to_numpy(copy=True);y=pd.DataFrame(b[:,bg]).rank(axis=1).to_numpy(copy=True);x-=x.mean(1)[:,None];y-=y.mean(1)[:,None]
 rho=(x*y).sum(1)/np.sqrt((x*x).sum(1)*(y*y).sum(1));aa=np.argsort(-a[:,bg],axis=1,kind='stable')[:,:46];bb=np.argsort(-b[:,bg],axis=1,kind='stable')[:,:46]
 top=np.array([len(set(x)&set(y)) for x,y in zip(aa,bb)]);return rho,top
def summary(x):
 x=np.asarray(x);return {'point':float(x[0]),'lower95':float(np.quantile(x[1:],.025)),'median':float(np.median(x[1:])),'upper95':float(np.quantile(x[1:],.975)),'valid_draws':int(np.isfinite(x[1:]).sum())}
cr=[];mr=[];vr=[];pr=[];checks={};allpack={}
for vi,v in enumerate(views):
 name=v['view'];domain=v['domain'];p,g,mn,b,den,bp=geom[domain]
 d=pd.read_csv(W/f'point_{name}.csv').direction.to_numpy();s0=-p@d;old=base[base.view==name].set_index('profile').loc[ids,'single'].to_numpy();err=np.max(np.abs(s0-old));assert err<1e-10
 s=np.vstack([s0,boot[:,vi,:]]);q,dn,tr=transform(s,domain);assert abs(q[0]+d@g)<1e-12
 direct_d=d-(d@g)*g;direct_p=p-b[:,None]*g;direct=-direct_p@direct_d/(np.linalg.norm(direct_p,axis=1)*np.linalg.norm(direct_d));de=np.nanmax(np.abs(direct-tr['single'][3][0]));assert de<1e-10
 checks[name]={'point_max_error':float(err),'direct_residual_error':float(de),'bootstrap_invalid':int((~np.isfinite(dn[1:])).sum())}
 for metric,val in [('negative_disease_axis_cosine',q),('disease_residual_norm',dn),('disease_axis_projection_squared',q*q)]:vr.append(dict(view=name,domain=domain,metric=metric,**summary(val)))
 allpack[name+'_single']=s;allpack[name+'_q']=q
 for kind,(full,ax,rem,res) in tr.items():
  assert np.all(np.isfinite(res));rho,top=rank_metrics(full,res)
  for metric,val in [('spearman_rho',rho),('top46_overlap',top)]:mr.append(dict(view=name,measure=kind,metric=metric,**summary(val)))
  for k in range(len(ids)):pr.append({'view':name,'profile':int(ids[k]),'measure':kind,'full':full[0,k],'axis_component':ax[0,k],'remainder':rem[0,k],'residual':res[0,k]})
  for k in cands:
   pf=pct(full,k);rr=pct(res,k)
   for metric,val in [('full_score',full[:,k]),('axis_component',ax[:,k]),('remainder',rem[:,k]),('residual_score',res[:,k]),('full_percentile',pf),('residual_percentile',rr),('percentile_change',rr-pf)]:cr.append(dict(view=name,profile=int(ids[k]),measure=kind,metric=metric,**summary(val)))
 print('Projection',name,flush=True)
np.savez_compressed(O/'bootstrap_projection_inputs.npz',profiles=ids,**allpack)
for filename,rows in [('candidate_intervals',cr),('ranking_intervals',mr),('disease_axis_intervals',vr),('point_decomposition',pr)]:pd.DataFrame(rows).to_csv(O/f'{filename}.csv',index=False)
tails=[]
for name,(ys,weights) in assignments.items():
 expr,em=binary(name+'_expr');p,g,mn,b,den,bp=geom['historical'];N=len(ys);scores=np.empty((N,len(ids)));directq=np.empty(N)
 for start in range(0,N,160):
  d=unit(weights[start:start+160]@expr.T);scores[start:start+len(d)]=-d@p.T;directq[start:start+len(d)]=-d@g
  if start%3200==0:print(name,start,'/',N,flush=True)
 q,dn,tr=transform(scores,'historical');assert np.max(np.abs(q-directq))<1e-12
 ii=labelmeta[name]['identity_index'];obs=allpack[name+'_single'][0];ie=np.max(np.abs(scores[ii]-obs));assert ie<1e-8
 np.savez_compressed(O/f'{name}_label_scores.npz',profiles=ids,single=scores,q=q,identity_index=ii)
 invalid=int((~np.isfinite(dn)).sum());checks[name].update({'label_N':N,'identity_error':float(ie),'invalid_label_disease_norms':invalid,'min_label_disease_residual_norm':float(np.nanmin(dn))})
 for kind,values in tr.items():
  for scale,x in [('full',values[0]),('residual',values[3])]:
   valid=np.isfinite(x).all()
   for k in cands:
    for statistic,z in [('score',x[:,k]),('percentile',pct(x,k))]:
     cnt=int(np.sum(z>=z[ii]-TOL)) if valid else None;pv=cnt/N if valid else np.nan
     if valid:assert cnt>=1
     tails.append({'view':name,'profile':int(ids[k]),'measure':kind,'scale':scale,'statistic':statistic,'observed':float(z[ii]),'tail_count':cnt,'N':N,'tail_probability':pv,'available':bool(valid)})
t=pd.DataFrame(tails);assert len(t)==32
pv=t.tail_probability.fillna(1).to_numpy();ix=np.argsort(pv);adj=np.empty(32);adj[ix]=np.minimum(1,np.minimum.accumulate((pv[ix]*32/np.arange(1,33))[::-1])[::-1]);t['BH32']=np.where(t.available,adj,np.nan);t.to_csv(O/'label_tail_diagnostics.csv',index=False)
savejson(O/'numerical_checks.json',checks);savejson(O/'environment.json',{'python':sys.version,'numpy':np.__version__,'pandas':pd.__version__,'platform':platform.platform(),'threads':4,'stochastic_draws':'Reused fixed prior2000; no new random draws','analysis_script_sha256':sha(W/'analyze.py')})
print(t.to_string(index=False));print('Complete',flush=True)
