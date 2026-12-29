"""Fixed measurement denominators and cluster paired statistics."""
from pathlib import Path as P
import pandas as pd,numpy as np,json
modes=[5,8,10];ct=[(10,5),(8,5),(10,8)]
cases=json.load(open('cases.json'))
batch=np.array([x['run'] for x in cases[::36]])
cohort=np.array([x['cohort'] for x in cases[::36]])
def limits(ww,y,window=False):
 rng=np.random.default_rng(4833)
 idx=ww if window else batch[ww]
 labels,i=np.unique(idx,return_inverse=True)
 ns=np.bincount(i);sums=np.bincount(i,weights=y)
 ww0=np.asarray(ww)
 kind=cohort[ww0[np.unique(i,return_index=True)[1]]]
 a,b=np.zeros((2,20000))
 for name in sorted(set(kind)):
  bins=np.flatnonzero(kind==name)
  r=rng.choice(bins,(20000,len(bins)))
  a+=sums[r].sum(1);b+=ns[r].sum(1)
 return np.percentile(100*a/b/12,[2.5,97.5])
def analyze():
 tags=['round1','round2']
 d=pd.concat([pd.read_csv(t+'/full.csv').assign(run=i+1) for i,t in enumerate(tags)],ignore_index=True)
 assert len(d)==7776 and not d.duplicated(['run','g','mode']).any()
 w=d.groupby(['window','run','mode']).agg(groups=('g','size'),clean=('clean','min'),requests=('request','sum'),added=('added','sum'),first=('first','min'),timely=('timely','sum'),success=('success','sum')).reset_index()
 assert len(w)==108*6 and (w.groups==12).all()
 w['qualifies']=(w.requests==3)&(w.added==3)&(w.clean==1)
 ok=w.groupby('window').qualifies.all()
 primary=ok[ok].index.to_numpy()
 print('eligible',len(primary),'excluded',ok[~ok].index.tolist())
 w.to_csv('windows.csv',index=False)
 print('failed checks');print(w[~w.qualifies].to_string(index=False))
 d['first_only']=d['first']*d.timely
 d['forced']=d.forced*d.request
 d['optional']=d.request-d.forced
 d['overdue']=d.success-d.timely
 d['switched_req']=d.change*d.request
 d['early']=d.request*(d.g%12<9)
 d['badstart']=d.attempts-1
 d['wait_switch']=d.wait*d.switch
 fields=['request','added','success','timely','overdue','forced','optional','early','badstart','wait','wait_switch','switched_req','change']
 counts=[];rows=[];pred=[]
 print('blocks',len(set(batch[primary])))
 for label,ww in [('scheduled',np.arange(108)),('paired',primary),('reserve',primary[cohort[primary]=='reserve']),('capture',primary[cohort[primary]=='capture']),('pristine',np.where(ok&w.groupby('window')['first'].min().eq(1))[0])]:
  if not len(ww):continue
  s=d[d.window.isin(ww)].copy()
  a=s.groupby(['mode','run'])[fields].sum().reset_index()
  counts.append(a.assign(subset=label,groups=len(ww)*12))
  if label in ('scheduled','paired','capture'):print(label,'\n',a.to_string(index=False))
  for m,r in s[s.request==1].groupby('mode'):
   pred.append(dict(subset=label,mode=m,n=len(r),mean=r.prob.mean(),observed=r.timely.mean(),brier=((r.prob-r.timely)**2).mean(),min=r.prob.min(),max=r.prob.max()))
  if label=='paired':
   ss=s[s.request.eq(1)].copy()
   ss['position']=ss.g%12+1
   ss.groupby(['mode','run','position'])[['request','timely','forced','success']].sum().to_csv('positions.csv')
   ss.groupby(['mode','run','forced'])[['request','timely','success']].sum().to_csv('forced.csv')
   s.groupby(['batch','mode','run'])[fields].sum().to_csv('blocks.csv')
  for field in ['timely','first_only','success','forced','early']:
   per=s.pivot_table(index='window',columns=['mode','run'],values=field,aggfunc='sum').sort_index()
   assert np.array_equal(per.index.to_numpy(),ww)
   for aa,bb in ct:
    diff=(per[aa]-per[bb]).to_numpy();u=diff.mean(1)
    lo,hi=limits(ww,u);wl,wh=limits(ww,u,True)
    a=s[s['mode']==aa].set_index(['run','g']).sort_index()
    b=s[s['mode']==bb].set_index(['run','g']).sort_index()
    both=a.request.astype(bool)&b.request.astype(bool)
    same=both&a.choice.eq(b.choice)
    assert a.index.equals(b.index)
    row=dict(subset=label,endpoint=field,contrast=f'{aa}-{bb}',groups=len(ww)*12,run1=diff[:,0].sum(),run2=diff[:,1].sum(),pp=u.mean()*100/12,lo=lo,hi=hi,window_lo=wl,window_hi=wh,wins=(a[field]>b[field]).sum(),losses=(a[field]<b[field]).sum(),both=both.sum(),same=same.sum(),ident_A=a[field][same].sum(),ident_B=b[field][same].sum(),sw_A=a[field][both&~same].sum(),sw_B=b[field][both&~same].sum(),own_A=a[field][~both].sum(),own_B=b[field][~both].sum(),stable=bool(lo>0 and np.all(diff.sum(0)>0)))
    rows.append(row)
    if field=='timely':print(label,row['contrast'],'net',row['run1'],row['run2'],'pp',np.round([row[k] for k in ['pp','lo','hi','window_lo','window_hi']],3))
 c=pd.DataFrame(rows);c.to_csv('contrasts.csv',index=False)
 pd.concat(counts).to_csv('counts.csv',index=False);pd.DataFrame(pred).to_csv('predictions.csv',index=False)
 p=pd.read_csv('../unit10_1228/formal-plot.csv');p=p[p.rate=='6 Mb/s'].copy()
 for key,cc in [('Revised vs adaptive','10-5'),('Direct vs adaptive','8-5'),('Revised vs direct','10-8')]:
  x=c[(c.subset=='paired')&(c.endpoint=='timely')&(c.contrast==cc)].iloc[0]
  p.loc[len(p)+8]=['1 Mb/s',key,x.pp,x.lo,x.hi,x.groups]
 p.to_csv('formal-plot.csv',index=False,float_format='%.12f')
if __name__=='__main__':analyze()
