"""Fit a direct head exclusively on requested radios. All transport estimates use milliseconds."""
from forest import inputs,score_all,header
import pandas as pd,numpy as np
from scipy.special import expit
from sklearn.metrics import log_loss,roc_auc_score
from sklearn.model_selection import GroupKFold
from sklearn.linear_model import LogisticRegression
from pathlib import Path as P
def features(p,e,t,end,h,a,r,m,pref,j,diff):
 p=np.clip(p,.0001,.9999)
 return np.stack((np.log(p/(1-p)),p,np.log1p(e),e,t,end,h,a,r,m,pref,j,diff),axis=-1)
def train():
 x,y,f,g=inputs()
 e=x[:,16:20].sum(1);p=score_all(x)[0]
 print(len(y),len(g),y.mean(),flush=True)
 d=pd.read_csv('dev/selected.csv')
 X=features(*(d[k].values for k in 'p e t end age arrival ready cpu prefix j diff'.split()))
 # Recoverable cases were sampled 1:2 in development. Correct their odds using ordinary host failures.
 weights=np.where(d.ok.values==1,y.mean()*3,(1-y.mean())*1.5)
 weights/=weights.mean()
 target=d.y.values
 def fit(tr,cols,c):
  u=X[tr][:,cols]
  mu=u.mean(0);scale=u.std(0)
  clf=LogisticRegression(C=c,max_iter=1200).fit((u-mu)/scale,target[tr],sample_weight=weights[tr])
  w=np.zeros(13);w[cols]=clf.coef_[0]/scale
  return w,clf.intercept_[0]-w[cols]@mu
 folds=list(GroupKFold(5).split(X,target,d.g))
 options=[]
 for cols in [list(range(13)),[0,2,4,5,6,7,8,12],[0,2,4,5,6],[0,4,5]]:
  for c in [.01,.03,.1,.3]:
   pr=np.empty(len(d))
   for tr,te in folds:
    w,b=fit(tr,cols,c);pr[te]=expit(X[te]@w+b)
   w,b=fit(np.arange(len(d)),cols,c)
   loss=log_loss(target,pr,sample_weight=weights);auc=roc_auc_score(target,pr,sample_weight=weights)
   print(len(cols),c,round(loss,6),round(auc,4),round(w[4]+w[5],4))
   if w[0]>0 and w[4]+w[5]<0:options.append((loss,len(cols),c,auc,w,b))
 loss,_,c,auc,w,b=min(options,key=lambda q:q[0])
 print('selected',loss,c,auc,w,b)
 # Selected response time vectors from real 1 Mb/s requests, recombined only for pricing.
 rng=np.random.default_rng(122810)
 grid=p[g];ids=rng.integers(0,len(X),size=(len(g),16,3))
 logits=(X[:,4:]@w[4:])[ids]+b+(np.log(np.clip(grid,.0001,.9999)/(1-np.clip(grid,.0001,.9999)))*w[0]+grid*w[1]+np.log1p(e[g])*w[2]+e[g]*w[3])[:,None,:]
 val=expit(logits).max(2).ravel()
 price=np.zeros((13,4),int);dp=np.zeros_like(price,dtype=float)
 for n in range(1,13):
  for j in range(1,min(3,n)+1):
   cost=dp[n-1,j]-dp[n-1,j-1] if n>j else 0.
   price[n,j]=round(cost*1e6);dp[n,j]=dp[n-1,j-1]+np.maximum(val,cost).mean()
 prior=np.quantile(p,(np.arange(20)+.5)/20)
 # Historical joint quantiles are used for pending candidates. No look-ahead into the current group.
 pending=np.quantile(expit(logits),(np.arange(20)+.5)/20)
 P('unit.h').write_text(header('unit_w',w)+header('unit_b',[b])+header('unit_pending',pending)+'static const int unit_price[52]={'+','.join(map(str,price.ravel()))+'};\n')
 np.savez('unit.npz',w=w,b=b,pending=pending,price=price,mu=X.mean(0),prior=y.mean(),cols=np.flatnonzero(w))
 print('pending',pending,'prices',price,'forecast quantiles',np.quantile(expit(X@w+b),[0,.05,.5,.95,1]))
if __name__=='__main__':train()
