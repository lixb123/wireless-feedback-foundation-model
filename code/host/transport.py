import json,sys
from pathlib import Path
import pandas as pd

def audit(tag):
    p=Path(tag); C=json.loads(Path('pilot.json' if tag.startswith('pilot') else 'cases.json').read_text()); logs=[json.loads(s) for s in (p/'log.jsonl').read_text().splitlines()]; miss=[json.loads(s) for s in (p/'miss.jsonl').read_text().splitlines()] if (p/'miss.jsonl').exists() else []
    rows=[]; errors=[]; seen=set(); valid=[z for z in logs if z.get('keep',True)]
    for z in valid:
        g,m=z['g'],z['mode']; key=(g,m); seen.add(key); rr=z['r']; case=C[3*g:3*g+3]
        done,cut,num,stamp0,mask0,k0,imm,later,stamp,stopmask,k,prob,bin=z['end']
        bad=[]; req=[int(i) for i,v in rr.items() if isinstance(v,dict) and (v.get('mask') or v.get('requested'))]
        if len(rr)!=3: bad.append('node_count')
        if done!=7 or cut<=0: bad.append('edge_end')
        if len(req)>1: bad.append('request_count')
        for si,v in rr.items():
            if 'error' in v: bad.append('worker_error'); continue
            j=int(si); c=case[j]
            for name,ok in [('id',v.get('id')==v.get('seq')==z['id']),('op',v.get('op')==v.get('act')==m),('load',v.get('load')==3),('size',v.get('size')==504),('fin',v.get('fin')==1),('rate',v.get('rate')==0),('orig',v.get('orig')==v.get('crc'))]:
                if not ok: bad.append(name)
            if v.get('crc')!=c['crc']: bad.append('first_crc')
            if v.get('added'):
                if v.get('mask')!=c['mask']:bad.append('mask_mismatch')
                if v.get('mask')!=v.get('requested') or v.get('reply')!=v.get('extra'): bad.append('reply_link')
                if int(v.get('mask',0)).bit_count()!=4: bad.append('four_symbols')
                if v.get('reply')!=c['reply']: bad.append('reply_crc')
                if v.get('final')!=c['success']: bad.append('repair_label')
        chosen=k if str(k) in rr and 'error' not in rr[str(k)] else (req[0] if req else -1)
        v=rr.get(str(chosen),{})
        exact=int(chosen>=0 and bool(v.get('mac')) and bool(v.get('final')) and v.get('mac')==case[chosen]['mac'])
        timely=int(exact and v.get('received')==1 and 0<v.get('total',0)<=40000)
        if bad: errors.append([g,m,','.join(sorted(set(bad)))])
        rows.append(dict(g=g,mode=m,window=g//12,batch=case[0]['run'],clean=int(not bad),errors=','.join(sorted(set(bad))),request=int(bool(req)),added=int(bool(v.get('added'))),choice=chosen,success=exact,timely=timely,received=v.get('received',0),total_us=v.get('total',0),cut_us=cut,decision_count=num,mask=int(v.get('mask',0)),prob=prob/1e6))
    d=pd.DataFrame(rows); d.to_csv(p/'transport-audit.csv',index=False); pd.DataFrame(errors,columns=['g','mode','errors']).to_csv(p/'transport-errors.csv',index=False)
    expected=len(C)//3*3; print(tag,'valid',len(d),'expected',expected,'attempts',len(logs),'miss',len(miss),'errors',len(errors),'clean_groups',d.groupby('g').clean.min().sum()); print(d.groupby('mode')[['clean','request','added','success','timely']].sum().to_string()); print('error types',pd.Series([e[2] for e in errors]).value_counts().to_dict())
    return 1 if len(d)!=expected or miss else 0
if __name__=='__main__':
    rc=0
    for t in sys.argv[1:]: rc|=audit(t)
    raise SystemExit(rc)
