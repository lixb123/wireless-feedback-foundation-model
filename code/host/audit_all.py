"""Reconstruct the two decisions and spend from each saved record independently of firmware."""
import sys,json,re,hashlib
from pathlib import Path as P
import numpy as np,pandas as pd
from scipy.special import expit
from forest import score_all
from delay import cov
def lines(p):return [json.loads(s) for s in p.read_text().splitlines()] if p.exists() else []
def check_lock():
 rows=P('locked.sha256').read_text(encoding='utf-8-sig').splitlines()
 for r in rows:
  a,f=r.split(maxsplit=1)
  assert hashlib.sha256(P(f).read_bytes()).hexdigest()==a,f
 print('verified locked files',len(rows),flush=True)
def audit(tag):
 path=P(tag);f='pilot' if tag.startswith('pilot') else 'cases'
 cases=json.load(open(f+'.json'));X=np.load(f+'.npy')
 cal=np.load('cal.npz');rrc,cc,pend=cal['repair'],cal['clock'],cal['pend']
 sigmoid=lambda x:expit(np.clip(x,-12,12))
 q=np.load('quota.npz'); w=np.load('unit.npz'); coeff=w['w'];bias=w['b'];unit=w['price']
 evt=X[:,16:20].sum(1).astype(int);pred=score_all(X)[0]
 delay=np.load('delay.npz');ww=delay['w'];cdf=delay['cdf'];future=np.load('policy.npz')['future']
 service=np.fromfile('service.bin',dtype='<f4').reshape(2,81)[1]
 pending=np.fromstring(re.search(r'count_pending\[20\]=\{([^\}]+)',P('quota.h').read_text())[1].replace('f',''),sep=',')
 pri=np.load('prior.npy')[0];missing=np.load('missing.npy')
 assert len(pending)==20
 costs=np.array(re.findall(r'\d+',P('quota.h').read_text().split('price[624]={')[1])).astype(int).reshape(2,6,13,4)
 assert np.array_equal(costs[:,:5],q['a'])
 logs=lines(path/'log.jsonl');miss=lines(path/'miss.jsonl')
 seen=set();ids=set();rows=[];errors=[];credit={};attempts={};badstart={(t['g'],t['mode']) for t in miss}
 def error(v):errors.append([g,m,z['id'],v])
 for z in logs:
  g,m,rr=z['g'],z['mode'],z['r'];key=g,m
  assert key not in seen and z['id'] not in ids
  ids.add(z['id']);attempts[key]=attempts.get(key,0)+1
  req=[int(i) for i,r in rr.items() if r.get('mask') or r.get('requested')]
  if not z['keep']:assert not req;continue
  seen.add(key);n=12-g%12;l=credit.setdefault((g//12,m),3)
  assert z['left']==l and z['spent']==len(req)<=min(l,1)
  credit[g//12,m]-=len(req)
  done,cut,num,s0,bits0,k0,imm,later,s,bits,k,prob,bin=z['end']
  complete=done==7 and cut>0 and len(rr)==3 and all('error' not in r for r in rr.values())
  row=dict(g=g,mode=m,window=g//12,batch=cases[g*3]['run'],trial=z['id'],clean=0,first=int(attempts[key]==1 and key not in badstart),attempts=attempts[key],request=len(req),left=l,added=0,success=0,timely=0,
           total=0,prob=prob/1e6,forced=int(l>=n),wait=int(s>s0>0),switch=0,change=0,cut=cut,decision=s,initial=s0,initial_count=bits0.bit_count(),scored=num)
  before=len(errors)
  if key in badstart:error('unknown')
  if not complete:error('incomplete')
  maxbase=0
  for st,v in rr.items():
   if 'error' in v:continue
   j=int(st);i=3*g+j;c=cases[i]
   if not(v['id']==v['seq']==z['id'] and v['act']==v['op']==m and v['node']==j and v['load']==v['count']==3 and v['size']==504 and v['rate']==0):error('report')
   if not(min(v['cpu'],65535)<=v['age']==v['txage']<=v['send']):error('timing')
   if v['orig']!=v['crc'] or c['crc']!=v['orig']:error('crc')
   if v['ok'] or v['events']!=evt[i]:error('events')
   if not(v['fin']==1 and v['total']>0 and v['received']==v['final']):error('fin')
   delta=abs(v['score']-round((q['table'][evt[i]] if m in (2,5) else pred[i])*1e6));maxbase=max(maxbase,delta)
   if delta>10:error('base_score')
   if j in req:
    if not(j==k and v['mask']==c['mask']==v['requested'] and v['mask'].bit_count()==4):error('mask')
    if not(v['added'] and v['reply']==v['extra']==c['reply'] and v['answer']):error('reply')
    exact=int(bool(v['added']) and v['mac']==c['mac'] and len(v['mac'])==118)
    if not(exact==v['final']==c['success']):error('truth')
    row.update(added=int(bool(v['added'])),success=exact,timely=int(exact and v['received']==1 and 0<v['total']<=40000),total=v['total'])
  if complete and s:
   r=[rr[str(j)] for j in range(3)]
   a=np.array([v['arrival_us'] for v in r])*.001
   h=np.array([v['age'] for v in r])*.001
   y=np.array([v['strength'] for v in r])*.001
   p=np.array([v['score'] for v in r])*1e-6
   e=np.array([v['events'] for v in r])
   tail=np.clip([cov(a,h,j)@ww for j in range(3)],-8,26)
   assert bin==2+int(a.max()>31) and bits.bit_count()==num and cut>=s
   static=coeff[0]*np.log(np.clip(p,.0001,.9999)/(1-np.clip(p,.0001,.9999)))+coeff[2]*np.log1p(e)
   def score(tus):
    t=tus*.001
    if m in (8,10):
     timing=bias+coeff[4]*t+coeff[5]*(t+tail)+coeff[6]*h+coeff[7]*a
     raw=static+timing+coeff[8]*y+coeff[12]*(y-a)
     off=timing+coeff[8]*t+coeff[12]*(t-a)
     if m==8:return sigmoid(raw),off
     lp=np.log(np.clip(p,.0001,.9999)/(1-np.clip(p,.0001,.9999)))
     rec=rrc[0]+rrc[1]*lp+rrc[2]*np.log1p(e)
     return sigmoid(rec)*sigmoid(cc[0]+cc[1]*(40-t-tail)+cc[2]*(np.clip(raw,-12,12)+3)),off
    if m in (5,9):clock=cdf[np.floor((60-t-tail)*4+.5).astype(int).clip(0,240)]
    else:
     age=np.array([v['age']+tus-v['arrival_us'] for v in r])
     clock=np.where(age>=40000,0,service[((40250-age)//500).clip(0,80)])
    return p*clock,clock
   def decide(tus,mask):
    pv,_=score(tus)
    eligible=[j for j in range(3) if mask>>j&1 and not r[j]['ok']]
    base=min(eligible,key=lambda j:e[j]);top=max(eligible,key=lambda j:(pv[j],p[j]))
    sel=base if m in (2,5) or pv[top]<=pv[base]+(.002 if m in (8,10) else .005) else top
    return sel,base,round(1e6*pv[sel])
   kk,bb,pp=decide(s,bits)
   if kk!=k:error('selection')
   if abs(pp-prob)>4:error('final_score')
   opportunity=(cal["price"][n,l] if m==10 else unit[n,l] if m==8 else costs[1,{2:0,5:1,9:3}[m],n,l])
   reward=r[k]['score'] if m==2 else prob
   if int(bool(l and (l>=n or reward>=opportunity)))!=len(req):error('spend')
   row.update(choice=k,base=bb,change=int(k!=bb),price=opportunity*1e-6,score_error=abs(pp-prob),base_error=maxbase,expected_later=0,later_error=0,imm_error=0)
   if s0:
    assert bits0.bit_count()==2 and m!=2
    kk,bb,ii=decide(s0,bits0);ix=[j for j in range(3) if bits0>>j&1];j=3-sum(ix)
    ev=[]
    for d in future[bin]:
     val,off=score(s0+round(1000*d))
     if m==8:pending_prob=sigmoid(off[j]+missing)
     elif m==10:
      t=(s0+round(1000*d))*.001
      pending_prob=sigmoid(pend[:,1])*sigmoid(cc[0]+cc[1]*(40-t-tail[j])+cc[2]*(np.clip(off[j]+pend[:,0],-12,12)+3))
     else:pending_prob=pending*off[j]
     ev.extend(np.maximum(val[ix].max(),pending_prob))
    ll=round(np.mean(ev)*1e6);defer=(later>imm+500 and 40000-round(tail[k0]*1000)>s0)
    if abs(ii-imm)>4 or kk!=k0:error('initial_score')
    if abs(ll-later)>4:error('wait_score')
    if defer!=(s>s0):error('wait')
    row.update(switch=int(k!=k0),expected_later=later/1e6,later_error=abs(ll-later),imm_error=abs(ii-imm))
   row['clean']=int(len(errors)==before)
  rows.append(row)
 d=pd.DataFrame(rows);u=pd.DataFrame(errors,columns=['g','mode','trial','issue'])
 d.to_csv(path/'full.csv',index=False);u.to_csv(path/'exceptions.csv',index=False)
 print(tag,len(logs),len(miss),len(seen),'unsatisfied budget',sum(x!=0 for x in credit.values()),'exceptions',u.issue.value_counts().to_dict())
 print(d.groupby('mode')[['request','added','success','timely','first','wait','switch','change','clean']].sum())
 print(d.groupby('mode')[['base_error','score_error','imm_error','later_error']].max())
 if len(seen)==len(cases):
  other=pd.read_csv(path/'transport-audit.csv')
  assert d[['g','mode','request','added','success','timely']].equals(other[['g','mode','request','added','success','timely']])
  assert set(seen)=={(g,m) for g in range(len(cases)//3) for m in (5,8,10)}
  print('transport and outcome cross-check OK')
if __name__=='__main__':
 if not sys.argv[1].startswith('pilot'):check_lock()
 for t in sys.argv[1:]:audit(t)
