"""Post-measurement forecast diagnostic. Same requested receiver, log timestamp and outcome."""
from pathlib import Path as P
import numpy as np,pandas as pd,json
from scipy.special import expit
from forest import score_all
from delay import cov
def forecast():
 x=np.load('cases.npy'); allp=score_all(x)[0]
 count=np.load('quota.npz')['table'];delay=np.load('delay.npz')
 cal=np.load('cal.npz');pars=(cal['repair'],cal['clock'])
 q=np.load('unit.npz');w=q['w'];b=q['b'];rows=[]
 valid=pd.read_csv('windows.csv').groupby('window').qualifies.all()
 for n,tag in enumerate(['round1','round2'],1):
  audit=pd.read_csv(tag+'/full.csv').set_index(['g','mode'])
  for z in map(json.loads,P(tag+'/log.jsonl').open()):
   g=z['g'];m=z['mode']
   if not(z['keep'] and z['spent'] and valid[g//12]):continue
   row=audit.loc[g,m];assert row.request and row.added and row.clean
   t=z['end'][8]*.001;j=z['end'][10]
   vs=[z['r'][str(k)] for k in range(3)]
   age=np.array([v['age'] for v in vs])*.001
   a=np.array([v['arrival_us'] for v in vs])*.001
   ready=vs[j]['strength']*.001;e=vs[j]['events'];c=count[e]
   p=np.clip(round(allp[g*3+j],6),.0001,.9999)
   tail=np.clip(cov(a,age,j)@delay['w'],-8,26)
   clock=delay['cdf'][int(np.clip(np.floor((60-t-tail)*4+.5),0,240))]
   log=b+w[0]*np.log(p/(1-p))+w[2]*np.log1p(e)+w[4]*t+w[5]*(t+tail)+w[6]*age[j]+w[7]*a[j]+w[8]*ready+w[12]*(ready-a[j])
   joint=expit(np.clip(log,-12,12))
   u=pars
   rr,cc=u
   recp=expit(np.clip(rr[0]+rr[1]*np.log(p/(1-p))+rr[2]*np.log1p(e),-12,12))
   ctp=expit(np.clip(cc[0]+cc[1]*(40-t-tail)+cc[2]*(np.clip(log,-12,12)+3),-12,12))
   rec=dict(run=n,g=g,window=g//12,m=m,j=j,outcome=row.timely,repaired=row.success,event=c*clock,product=p*clock,direct=joint,revised=recp*ctp,rec=recp,conditional=ctp,dispatch_ms=t,finish_ms=t+tail,total_ms=row.total*.001)
   assert abs(rec[{5:'event',8:'direct',10:'revised'}[m]]-row.prob)<.00002,rec
   rows.append(rec)
 d=pd.DataFrame(rows);d.to_csv('same-action.csv',index=False);out=[]
 assert len(d)==valid.sum()*2*3*3
 for name,s in [('all',d),('direct_high',d[d.direct>=.10]),('revised_high',d[d.revised>=.10]),('low',d[d.direct<.1])]+list(d.groupby('m'))+[('run1',d[d.run==1]),('run2',d[d.run==2])]:
  if not len(s):continue
  for method in ['event','direct','revised']:
   p=s[method];y=s.outcome
   out.append(dict(subset=name,method=method,n=len(s),timely=y.sum(),mean=p.mean(),observed=y.mean(),bias=p.mean()-y.mean(),brier=np.mean((p-y)**2)))
  if name in ('all','direct_high','revised_high'):
   from stats import batch,cohort
   delta=(s.direct-s.outcome)**2-(s.revised-s.outcome)**2
   grouped=pd.DataFrame(dict(delta=delta.to_numpy(),batch=batch[s.window],kind=cohort[s.window])).groupby(['kind','batch']).delta.agg(['sum','size'])
   vals=np.zeros((2,20000));rng=np.random.default_rng(4833)
   for _,df in grouped.groupby(level=0):
    idx=rng.integers(len(df),size=(20000,len(df)))
    vals+=df.to_numpy()[idx].sum(1).T
   print(name,'direct minus revised Brier',delta.mean(),np.percentile(vals[0]/vals[1],[2.5,97.5]))
 print('MAE finish MS',abs(d.total_ms-d.finish_ms).mean(),'recovery forecast',d.rec.mean(),'actual',d.repaired.mean())
 u=d[d.repaired==1];print('conditional forecast',len(u),u.conditional.mean(),u.outcome.mean())
 f=pd.DataFrame(out);f.to_csv('calibration.csv',index=False);print(f.to_string(index=False))
if __name__=='__main__':forecast()
