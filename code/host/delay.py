"""Estimate terminal completion from fragment timestamps available at dispatch."""
from pathlib import Path as P
import numpy as np,pandas as pd
from scipy.optimize import minimize
from policy import header
def cov(a,h,j):
 # Arrival and terminal elapsed in ms, known at the edge.
 d=a-h
 return np.array([1.,j==1,j==2,d[j],min(d),max(d),np.mean(d),max(a)-a[j],max(a)-min(a),h[j],max(a),a[j]==max(a),a[j]==min(a)],float)
def history(tag):
 p=P('../elapsed_1227')/tag
 v=pd.read_csv(p/'audit.csv').query('clean==1 and ms>0')
 b=pd.read_csv(p/'timing.csv')
 b=b.pivot(index=['g','mode'],columns='node',values=['arrival','age']).loc[pd.MultiIndex.from_frame(v[['g','mode']])]
 x=np.array([cov(a,h,j) for a,h,j in zip(b.arrival.values*.001,b.age.values*.001,v.slot)])
 return x,(v.ms-v.cut).values,v
def fit(x,y):
 def f(w):
  r=x@w-y;v=np.sqrt(r*r+.16)
  pen=w.copy();pen[0]=0
  return v.sum()+4*pen@pen,x.T@(r/v)+8*pen
 return minimize(f,np.zeros(x.shape[1]),jac=True,method='BFGS').x
if __name__=='__main__':
 X,Y,V=zip(*map(history,['slow','slow2']))
 for j in (0,1):
  w=fit(X[j],Y[j])
  v=V[1-j];n=len(v)
  for tag,z in [('local',v.age+v.compute*.001+13-v.cut),('offset',np.median(Y[j])+np.zeros(n)),('conditional',X[1-j]@w)]:
   err=z-Y[1-j]
   print('held',1-j,n,tag,np.round([abs(err).mean(),np.median(abs(err)),np.mean((v.cut+z<=40)==(v.ms<=40))],4))
 x=np.vstack(X);y=np.hstack(Y)
 w=fit(x,y)
 e=y-x@w
 q=np.quantile(e,[.1,.25,.5,.75,.9])
 c=np.array([((e<=t).sum()+1)/(1+len(y)) for t in np.arange(-20,40.25,.25)])
 print(len(y),w,q)
 P('delay.h').write_text(header('delay_w',w)+header('delay_cdf',c))
 np.savez('delay.npz',w=w,cdf=c,q=q)
