from gain import *
def full(z,x):
 return np.column_stack([z,x[:,1:8],x[:,56:64],x[:,20:24]]).astype('f')
def evaluate(t,X):
 a=np.full(len(X),t['intercept'],float);indices=np.arange(len(X))
 for ids,sep,left,right,v in zip(*(t[s] for s in ('feat','sep','left','right','value'))):
  j=np.zeros(len(X),int)
  for i in range(3):
   b=ids[j];j=np.where(b<0,j,np.where(X[indices,b]<=sep[j],left[j],right[j]))
  a+=v[j]
 return expit(a)
def score_all(x):
 c=np.load('gain.npz')['weights'];r=[]
 for i,net in enumerate(bases(x)):
  z=features(x,net)
  r.append(.5*(prob(z,c[i])+evaluate(np.load('tree%d.npz'%i),full(z,x))))
 return np.array(r)
def run():
 from sklearn.ensemble import HistGradientBoostingClassifier
 x,y,f,g=inputs();c=np.load('gain.npz')['weights'];prior=[];blocks=[]
 for i,net in enumerate(bases(x)):
  z=features(x,net);v=full(z,x)
  model=HistGradientBoostingClassifier(max_iter=95,learning_rate=.075,max_leaf_nodes=4,min_samples_leaf=85,l2_regularization=3,random_state=71,early_stopping=False).fit(v,y)
  t=dict(intercept=float(model._baseline_prediction[0,0]))
  for dest,src,dtype in [('feat','feature_idx','i1'),('sep','num_threshold','f'),('left','left','i1'),('right','right','i1'),('value','value','f')]:
   a=np.zeros((95,7),dtype=dtype)
   for k,h in enumerate(model._predictors):
    u=h[0].nodes;a[k,:len(u)]=u[src]
    if dest=='feat':a[k,:len(u)][u['is_leaf']>0]=-1
    if dest=='sep':
     for j,th in enumerate(u[src]):
      if a[k,j]>th:a[k,j]=np.nextafter(a[k,j],np.float32(-np.inf))
   t[dest]=a
  p=evaluate(t,v)
  print(i,abs(p-model.predict_proba(v)[:,1]).max())
  assert abs(p-model.predict_proba(v)[:,1]).max()<.00001
  np.savez('tree%d.npz'%i,**t)
  blocks.append(t)
  mix=.5*(p+prob(z,c[i]))
  prior.append(np.quantile(mix,(np.arange(20)+.5)/20))
 out=header('adapt_prior',prior)+header('bias_tree',[b['intercept'] for b in blocks])
 for k in ['feat','sep','left','right','value']:
  a=np.stack([b[k] for b in blocks]).ravel()
  if k in ('sep','value'):out+=header('tree_'+k,a)
  else:out+='static const int8_t tree_'+k+'[]={'+','.join(map(str,a))+'};\n'
 P('tree.h').write_text(out);np.save('prior.npy',prior)
 print('export ok')
if __name__=='__main__':run()
