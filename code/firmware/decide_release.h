#include "policy.h"
#include "delay.h"
#include "gain.h"
#include "tree.h"
#include "quota.h"
#include "unit.h"
#include "missing.h"
#include "cal.h"
static int learned(int c){return c==6||c==7||c==9||c==8||c==10;}
static int score(Frame *z,int cmd){
 float *x=z->x;int e=z->events;
 if(cmd==2||cmd==5)return lrintf(1000000.f*count_score[e<512?e:511]);
 float raw=rawscore(z,cmd==7?7:9)*.001f;
 if(!learned(cmd)){
  float a=coeff[13];
  float u[13]={raw,log1pf(x[30]),log1pf(x[31]),e,x[16],x[17],x[37]/(1+x[30]),x[44],x[45],fminf(8,x[60]+x[61]),fminf(8,x[62]+x[63]),log1pf(x[40]),sqrtf(z->coarse)};
  for(int k=0;k<13;k++)a+=coeff[k]*u[k];
  return lrintf(1000000.f/(1.f+expf(-a)));
 }
 int net=cmd==7;float peak=0,total=0;
 for(int i=24;i<30;i++)peak=fmaxf(peak,x[i]);
 for(int i=16;i<24;i++)total+=x[i];
 float u[53]={raw,e,sqrtf(e),x[16],x[17],total,z->coarse,log1pf(x[30]),log1pf(x[31]),log1pf(x[40]),x[44],x[45],x[41],x[43],
 fminf(12,x[64]),fminf(12,x[66]),fminf(6,x[65]),fminf(6,x[67]),fminf(5,x[68]),x[69],fminf(10,x[70]),fminf(10,x[71]),x[72],x[73],x[74],x[75],log1pf(x[76]),log1pf(x[77]),x[78],x[79],x[37]/(1+x[30]),x[77]/(1+x[77]+x[76]),peak,log1pf(x[32])};
 for(int k=0;k<7;k++)u[34+k]=x[1+k];
 for(int k=0;k<8;k++)u[41+k]=x[56+k];
 for(int k=0;k<4;k++)u[49+k]=x[20+k];
 const float *p=gain_weights+35*net;
 float a=p[34],b=bias_tree[net];
 for(int k=0;k<34;k++)a+=p[k]*u[k];
 for(int t=0;t<95;t++){
  int base=(95*net+t)*7,j=base;
  while(tree_feat[j]>=0)j=base+(u[tree_feat[j]]<=tree_sep[j]?tree_left[j]:tree_right[j]);
  b+=tree_value[j];
 }
 return lrintf(500000.f*(1.f/(1+expf(-a))+1.f/(1+expf(-b))));
}
static float service[2][81],tail_ms[3];
static int wait_until;
static void estimate_tail(void){
 float a[3],h[3],d[3],lo=1e6f,hi=-1e6f,first=1e6f,last=-1e6f,mean=0;
 for(int j=0;j<3;j++){
  a[j]=(inbox[j].at-origin)*.001f;h[j]=inbox[j].elapsed*.001f;d[j]=a[j]-h[j];
  lo=fminf(lo,d[j]);hi=fmaxf(hi,d[j]);first=fminf(first,a[j]);last=fmaxf(last,a[j]);mean+=d[j]/3;
 }
 for(int j=0;j<3;j++){
  float u[13]={1,j==1,j==2,d[j],lo,hi,mean,last-a[j],last-first,h[j],last,a[j]==last,a[j]==first};
  float s=0;for(int i=0;i<13;i++)s+=u[i]*delay_w[i];
  tail_ms[j]=fmaxf(-8,fminf(26,s));
 }
}
static int adapt(int cmd,int bin){return bin>=2&&(cmd==9||cmd==5||cmd==7||cmd==6||cmd==8||cmd==10);}
// Working scale: ms. Terminal elapsed time is recorded at last-fragment submission.
static float timing_part(int j,int stamp,float ready_ms){
 const float t=stamp*.001f, end=t+tail_ms[j], h=inbox[j].elapsed*.001f;
 const float arrival=(inbox[j].at-origin)*.001f;
 return unit_b[0]+unit_w[4]*t+unit_w[5]*end+unit_w[6]*h+unit_w[7]*arrival+
     unit_w[8]*ready_ms+unit_w[12]*(ready_ms-arrival);
}
static inline float logistic(float a){
 return 1.f/(1.f+expf(-fmaxf(-12.f,fminf(12.f,a))));
}
static float joint_prob(int j,int stamp){
 float p=fmaxf(.0001f,fminf(.9999f,res[j].rc[5]*.000001f));
 float a=timing_part(j,stamp,res[j].rc[8]*.001f);
 return logistic(a+unit_w[0]*logf(p/(1.f-p))+unit_w[2]*log1pf((float)fr[j].events));
}
static float calibrated(int j,int stamp,float raw_a,float rec_a){
 const float margin=40.f-stamp*.001f-tail_ms[j];
 const float clk=time_coef[0]+time_coef[1]*margin+time_coef[2]*(fmaxf(-12,fminf(12,raw_a))+3.f);
 return logistic(rec_a)*logistic(clk);
}
static float revised(int j,int stamp){
 const float p=fmaxf(.0001f,fminf(.9999f,res[j].rc[5]*.000001f));
 const float lp=logf(p/(1.f-p)),le=log1pf((float)fr[j].events);
 const float raw_a=timing_part(j,stamp,res[j].rc[8]*.001f)+unit_w[0]*lp+unit_w[2]*le;
 return calibrated(j,stamp,raw_a,rec_coef[0]+rec_coef[1]*lp+rec_coef[2]*le);
}
static float clockp(int cmd,int bin,int j,int t){
 if(adapt(cmd,bin)){
  int k=(int)floorf((60-t*.001f-tail_ms[j])*4+.5f);
  return delay_cdf[k<0?0:k>240?240:k];
 }
 int a=inbox[j].elapsed+t-(inbox[j].at-origin);
 if(a>=40000)return 0;
 int idx=(40250-a)/500;
 return service[bin/2][idx>80?80:idx];
}
static int record[10];
static int decision(int cmd,int mask,int stamp,int compare){
 int last=0;for(int j=0;j<3;j++)if(inbox[j].at-origin>last)last=inbox[j].at-origin;
 int low=inbox[0].rate==0,bin=low*2+(last>(low?31000:18000));
 if(adapt(cmd,bin))estimate_tail();
 int fixed=(cmd==2),k=-1,pending_slot=-1,base=-1;float best=-1;
 float prob[3]={0};
 for(int i=0;i<3;i++){
  if(!(mask&(1<<i))){pending_slot=i;continue;}
  if(res[i].rc[3])continue;
  if(base<0||fr[i].events<fr[base].events)base=i;
  float p=res[i].rc[5]*.000001f;
  prob[i]=(cmd==10)?revised(i,stamp):(cmd==8)?joint_prob(i,stamp):p*clockp(cmd,bin,i,stamp);
  if(prob[i]>best||(prob[i]==best&&res[i].rc[5]>res[k].rc[5])){best=prob[i];k=i;}
 }
 if(base<0)return -1;
 if(cmd==10||cmd==8){if(prob[k]<=prob[base]+.002f)k=base;}
 else if(cmd==6||cmd==5||fixed||(learned(cmd)&&prob[k]<=prob[base]+.005f))k=base;
 record[5]=stamp;record[6]=mask;record[7]=k;
 record[8]=lrintf(prob[k]*1000000.f);record[9]=bin;
 if(compare&&pending_slot>=0&&!fixed){
  float ew=0;
  for(int a=0;a<3;a++){
   int t=stamp+lrintf(future[3*bin+a]*1000.f);float nowbest=0;
   for(int i=0;i<3;i++)if((mask&(1<<i))&&!res[i].rc[3])
     nowbest=fmaxf(nowbest,cmd==10?revised(i,t):cmd==8?joint_prob(i,t):res[i].rc[5]*.000001f*clockp(cmd,bin,i,t));
   if(cmd==10){
     float v=timing_part(pending_slot,t,t*.001f);
     for(int i=0;i<20;i++)ew+=fmaxf(nowbest,calibrated(pending_slot,t,v+pairq[2*i],pairq[2*i+1]));
    }
   else if(cmd==8){
     float v=timing_part(pending_slot,t,t*.001f);
     for(int i=0;i<20;i++)ew+=fmaxf(nowbest,logistic(v+unit_missing[i]));
    }
   else{
    float late=clockp(cmd,bin,pending_slot,t);
    const float *q=learned(cmd)?adapt_prior+20*(cmd==7):count_pending;
    for(int i=0;i<20;i++)ew+=fmaxf(nowbest,q[i]*late);
   }
  }
  ew/=60;
  record[0]=stamp;record[1]=mask;record[2]=k;record[3]=record[8];record[4]=lrintf(ew*1000000.f);
  int age=inbox[k].elapsed+stamp-(inbox[k].at-origin);
  int reserve=bin<2?5500:7000;
  wait_until=adapt(cmd,bin)?40000-lrintf(tail_ms[k]*1000.f):stamp+40000-age-reserve;
  if(record[4]>record[3]+500&&wait_until>stamp)return -2;
 }
 return k;
}
