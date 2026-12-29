from pathlib import Path as P
import numpy as np,json,pandas as pd
from small import score
from scipy.special import expit
old=P('../residual_1226')
def bases(x):
 return [score(np.load('small'+s+'0.npz'),x) for s in ['cross','only']]
def design(x,s):
 n=x[:,30];events=x[:,16:20].sum(1)
 return np.column_stack([s,np.log1p(n),np.log1p(x[:,31]),events,x[:,16],x[:,17],x[:,37]/(1+n),x[:,44],x[:,45],np.minimum(x[:,60]+x[:,61],8),np.minimum(x[:,62]+x[:,63],8),np.log1p(x[:,40]),np.sqrt(x[:,8:12].sum(1))])
def calc(x,coef):
 X=[design(x,s) for s in bases(x)]
 return np.stack([expit(xx@z[:-1]+z[-1]) for xx,z in zip(X,coef[:2])]+[expit(x[:,16:20].sum(1)*coef[2,0]+coef[2,-1])])
def inputs(k):
 return np.load(old/(k+'.npy')),np.array([r['success'] for r in json.loads((old/(k+'.json')).read_text())])
def fit(x,y):
 from sklearn.linear_model import LogisticRegression
 arr=[]
 for v in [design(x,s) for s in bases(x)]+[x[:,16:20].sum(1)[:,None]]:
  m=v.mean(0);sd=v.std(0).clip(1e-5)
  model=LogisticRegression(C=.035 if len(m)>1 else 1.).fit((v-m)/sd,y)
  a=model.coef_[0]/sd;z=np.zeros(14);z[:len(a)]=a;z[-1]=model.intercept_[0]-a@m
  arr.append(z)
 return np.array(arr)
def header(n,a):
 a=np.array(a).ravel()
 return 'static const float '+n+'['+str(len(a))+']={'+','.join('%.9ef'%v for v in a)+'};\n'
def train():
 from sklearn.metrics import roc_auc_score
 x,y=inputs('challenge');v,w=inputs('ordinary')
 # Fit on historical challenge groups, evaluate by holding out each capture batch.
 g=np.array([r['run'] for r in json.loads((old/'challenge.json').read_text())])
 pred=np.zeros((3,len(y)))
 for i in range(1,10):
  b=g==i;pred[:,b]=calc(x[b],fit(x[~b],y[~b]))
 for p in [*pred,*bases(x),-x[:,16:20].sum(1)]:
  print('old diagnostic',roc_auc_score(y,p),y.reshape(-1,3)[np.arange(len(y)//3),p.reshape(-1,3).argmax(1)].sum())
 z=fit(x,y)
 ps=calc(x,z)
 # Empirical distribution of the pending candidate on historical examples.
 q=np.quantile(ps,(np.arange(20)+.5)/20,axis=1).T
 frames=[]
 for i,t in enumerate(['main','repeat','slow','slow2']):
  d=pd.read_csv(old/t/'audit.csv')
  t0=pd.read_csv(old/t/'timing.csv')
  t0=t0.groupby(['g','mode']).agg(last=('arrival','max'),middle=('ready','median'),end=('ready','max')).reset_index()
  d=d.merge(t0);d=d[(d.req==1)&(d.complete==1)].copy()
  d['low']=int(i>1)
  d['tail']=np.where((d.ms>0)&(d.added==1),d.ms-d.cut,1e4)
  d['delay']=np.maximum(0,d.end-np.maximum(d.middle,d['last']))/1000
  frames.append(d)
 d=pd.concat(frames)
 cdf=[];future=[]
 grid=np.arange(-12,41,.5)
 for low in [0,1]:
  e=d[d.low==low]
  print('rate',low,len(e))
  for late in [0,1]:
   u=e[(e['last']> (31000 if low else 18000))==late]
   t=u['tail'].values
   for slot in range(3):
    r=u[u.slot==slot]['tail'].values
    cdf.append([(.65*((t<=b).sum()+.5)/(len(t)+1)+.35*((r<=b).sum()+.5)/(len(r)+1)) for b in grid])
   h=u[u.delay>0].delay
   print('late',late,len(u),'wait',h.quantile([.2,.5,.8]).values,'timing',u['tail'].quantile([.2,.5,.8]).values)
   future.append(h.quantile([.2,.5,.8]).values)
 np.savez('policy.npz',coef=z,q=q,cdf=cdf,future=future)
 P('policy.h').write_text(header('coeff',z)+header('pending_prob',q)+header('timing',cdf)+header('future',future))
 print('weights',z)
if __name__=='__main__':train()
