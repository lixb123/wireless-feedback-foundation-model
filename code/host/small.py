import os
os.environ['OPENBLAS_NUM_THREADS']='1';os.environ['OMP_NUM_THREADS']='1'
import numpy as np
def load(tag):
 d=np.load(tag+'.npz')
 return d['X'],d['Y']
def norm(x):return np.column_stack([x[:,:64],x[:,8:12].sum(1),x[:,16:20].sum(1),x[:,16:24].sum(1),x[:,24:30].max(1),x[:,30]/(1+x[:,16:20].sum(1)),x[:,35]/(1+x[:,16:24].sum(1)),x[:,37]/(1+x[:,30]),x[:,41]/(1+x[:,42])]).astype('f')[:,[30,31,32,40,41,42,44,45,56,57,60,61,64,65,66,70]]
def infer(d,x):
 u=((norm(x)-d['mu'])*d['scale']).clip(-5,5)
 return np.mean([np.maximum(u@w.T+b,0)@v.T+c for w,b,v,c in zip(d['w'],d['b'],d['v'],d['c'])],0)
def fit(tag,r=0):
 import torch
 from torch import nn
 from torch.nn import functional as F
 torch.set_num_threads(1)
 xs,ys=load('source');xt,yt=load('target')
 i=np.random.default_rng(812).choice(len(xt),128,False)
 xt=xt[i];yt=yt[i]
 mu=norm(xt).mean(0);scale=1/np.maximum(.0001,norm(xt).std(0))
 nets=[]
 for z in range(3*r,3*r+3):
  torch.manual_seed(440+z);model=nn.Sequential(nn.Linear(16,16),nn.ReLU(),nn.Linear(16,5))
  def train(x,y,steps,lr):
   u=torch.tensor(((norm(x)-mu)*scale).clip(-5,5))
   v=torch.tensor(y).float()
   p=torch.where(v[:,0]>0)[0];n=torch.where(v[:,0]==0)[0]
   opt=torch.optim.AdamW(model.parameters(),lr=lr,weight_decay=.05)
   for _ in range(steps):
    ix=torch.randint(len(x),(128,));a=model(u[ix]);b=v[ix]
    loss=F.binary_cross_entropy_with_logits(a,b)
    if len(p):
     ip=p[torch.randint(len(p),(32,))];neg=n[torch.randint(len(n),(32,3))]
     sc=model(u[ip])[:,0];sn=model(u[neg])[:,:,0]
     loss+=.4*F.softplus(sn-sc[:,None]).mean()
    opt.zero_grad();loss.backward();opt.step()
  if tag=='only':train(xt,yt,300,.004)
  else:train(xs,ys if tag=='cross' else np.random.default_rng(305+z).permutation(ys),300,.004)
  train(xt,yt,12,.0007)
  nets.append([p.detach().numpy() for p in model.parameters()])
 return dict(mu=mu,scale=scale,**dict(zip('wbvc',map(np.stack,zip(*nets)))))
def score(d,x):
 a=infer(d,x);return a[:,0]+a.mean(1)
if __name__=='__main__':
 from sklearn.metrics import roc_auc_score as auc
 x,y=load('dev');z=y[:,0]
 print('targets',load('target')[1][np.random.default_rng(812).choice(1007,128,False)].sum(0))
 for tag in ['cross','only','shuffle']:
  for j in range(5):
   d=fit(tag,j);np.savez("small"+tag+str(j)+'.npz',**d)
   print(tag,j,round(auc(z,score(d,x)),4),flush=True)

