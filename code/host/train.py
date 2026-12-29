"""Grouped development on past transactions only. All time covariates are in ms."""
import pandas as pd,numpy as np,json
from pathlib import Path as P
from scipy.special import expit,logit
from scipy.optimize import minimize
from sklearn.model_selection import GroupKFold
from forest import score_all,header
from delay import cov
from fit import features
root=P('../unit10_1228')
old=np.load('unit.npz');w=old['w'];bias=old['b'];dw=np.load('delay.npz')['w']
def fit(Z,y,b0,bounds,pen):
 def f(b):
  a=Z@b
  return np.logaddexp(0,a).sum()-a@y+.5*pen*((b-b0)**2).sum(), Z.T@(expit(a)-y)+pen*(b-b0)
 r=minimize(f,b0,jac=True,method='L-BFGS-B',bounds=bounds);assert r.success,r
 return r.x
def repair(Z,y,pen):
 return fit(Z,y,np.array([0.,1.,0.]),[(None,None),(.25,1.5),(-2.,0.)],pen)
def clock(Z,y,pen):
 return fit(Z,y,np.array([0.,1.,.3]),[(None,None),(.01,3.),(0.,1.5)],pen)
def param(p,e):
 return np.stack([np.ones_like(p),logit(np.clip(p,.0001,.9999)),np.log1p(e)],axis=-1)
def qtime(end,direct):
 return np.stack([np.ones_like(end),40-end,direct+3],axis=-1)
def prior():
 x=np.load(root/'cases.npy')
 pr=np.round(score_all(x)[0],6); ev=x[:,16:20].sum(1)
 c=json.load(open(root/'cases.json'))
 y=np.array([v['success'] for v in c])
 Z=param(pr,ev)
 tx=pd.read_csv(root/'same-action.csv')
 ids=(tx.g*3+tx.j).values
 tt=pd.read_csv(root/'dev/selected.csv')
 tt=tt[tt.ok==1]
 old_z=features(*(tt[k].values for k in 'p e t end age arrival ready cpu prefix j diff'.split()))@w+bias
 A=qtime(tt.end.values,np.clip(old_z,-12,12));D=qtime(tx.finish_ms.values,logit(tx.joint.to_numpy()))
 assert len(tx)==1248 and len(A)==1153
 return Z,y,tx,ids,A,tt.y.to_numpy(),D
def train():
 Z,y,tx,ids,A,yy,D=prior()
 print('prior candidates, recovered, requested, recovered, timely',len(y),y.sum(),len(tx),y[ids].sum(),tx.outcome.sum())
 def fit_fold(tr,pen,pt):
  rr=repair(Z[tr],y[tr],pen)
  ix=np.isin(ids,tr)&(y[ids]==1)
  cc=clock(np.vstack((A,D[ix])),np.r_[yy,tx.outcome.values[ix]],pt)
  return rr,cc
 def diagnostic(p):
  h=tx.joint.values>.1
  return np.mean((tx.outcome.values-p)**2),np.mean(p[h]),np.mean(tx.outcome.values[h]),np.mean((p[h]-tx.outcome.values[h])**2)
 print('direct before',diagnostic(tx.joint.values))
 results=[];lab=tx.outcome.to_numpy()
 for lam in (1,10,40):
  for pt in (1,20):
   out=np.zeros(len(ids))
   for tr,te in GroupKFold(5).split(Z,y,np.arange(len(y))//36):
    rr,cc=fit_fold(tr,lam,pt);ii=np.isin(ids,te)
    out[ii]=expit(Z[ids[ii]]@rr)*expit(D[ii]@cc)
   loss=diagnostic(out)
   print(lam,pt,*loss)
   results.append((loss[0],lam,pt,out))
 loss,lam,pt,out=min(results,key=lambda t:t[0])
 rr,cc=fit_fold(np.arange(len(y)),lam,pt)
 print('chosen',lam,pt,'repair',rr,'conditional ms',cc)
 tx.assign(pred=out,repair=y[ids]).to_csv('development.csv',index=False)
 # Both terms for a pending radio come from the same historical candidate.
 V=np.column_stack([Z[:,1:3]@w[[0,2]],Z@rr])
 pend=V[np.argsort(V[:,1])[(len(V)*(np.arange(20)+.5)/20).astype(int)]]
 value=[];dispatch=[]
 clean=set(tx.window)
 for tag in ['round1','round2']:
  for v in map(json.loads,(root/tag/'log.jsonl').open()):
   if not v['keep'] or v['g']//12 not in clean or v['mode']!=10:continue
   r=[v['r'][str(i)] for i in range(3)]
   a=np.array([u['arrival_us'] for u in r])*.001;h=np.array([u['age'] for u in r])*.001
   ready=np.array([u['strength'] for u in r])*.001;e=np.array([u['events'] for u in r])
   p=np.array([u['score'] for u in r])*1e-6
   end=v['end'];t=np.ones(3)*end[8]/1000;finish=t+np.clip([cov(a,h,j)@dw for j in range(3)],-8,26)
   direct=features(p,e,t,finish,h,a,ready,t,t,t,ready-a)@w+bias
   repair_p=expit(param(p,e)@rr)
   timed=expit(qtime(finish,np.clip(direct,-12,12))@cc)
   vals=repair_p*timed
   js=[j for j in range(3) if end[9]>>j&1]
   base=min(js,key=lambda j:e[j]);top=max(js,key=lambda j:(vals[j],p[j]))
   k=base if vals[top]<=vals[base]+.002 else top
   value.append(vals[k]);dispatch.append([tag,v['g'],k,vals[k],end[11]/1e6])
 val=np.asarray(value);assert len(val)==1248
 # Empirical opportunity costs after the real availability and switching filters.
 price=np.zeros((13,4),int);dp=np.zeros_like(price,dtype=float)
 for n in range(1,13):
  for j in range(1,min(3,n)+1):
   cost=dp[n-1,j]-dp[n-1,j-1] if n>j else 0.
   price[n,j]=round(cost*1e6); dp[n,j]=dp[n-1,j-1]+np.maximum(val,cost).mean()
 print('opening price new,previous',price[12,3],old['price'][12,3])
 d=pd.DataFrame(dispatch,columns=['tag','g','j','value','old']);d['window']=d.g//12
 results=[]
 for label,field,table in [('old','old',old['price']),('calibrated_old_threshold','value',old['price']),('calibrated_new_threshold','value',price)]:
  force=early=0;expect=0.
  for _,z in d.groupby(['tag','window']):
   left=3
   for i,p in enumerate(z.sort_values('g')[field]):
    if left and (left>=12-i or round(p*1e6)>=table[12-i,left]):
     force+=int(left==12-i);early+=int(i<9);left-=1;expect+=p
   assert left==0
  print(label,'replay forced',force,'before group 10',early,'mean selected score',expect/312)
 np.savez('cal.npz',repair=rr,clock=cc,pend=pend,price=price)
 P('cal.h').write_text(header('rec_coef',rr)+header('time_coef',cc)+header('pairq',pend)+'static const int release_price[52]={'+','.join(map(str,price.ravel()))+'};\n')
if __name__=='__main__':train()
