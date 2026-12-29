#include "hint.h"
#include "residual.h"
#include "net.h"
typedef struct {int rc[19];uint32_t a,b;uint8_t mac[59];} Result;
static Result res[3];static Frame fr[3];
static int16_t (*fw_alt)[64];
static int origin;static TaskHandle_t other;
static volatile int pending=-1,ready5[3],work2;
static int score(Frame *z,int cmd){
 float *x=z->x;
 if(cmd==8)return -z->coarse;
 if(cmd==1||cmd==2)return -z->events;
 if(cmd==5)return z->absSum;
 if(cmd==0)return -(int)(x[60]+x[61]+x[62]+x[63]);
 int net=cmd==7;
 float u[16]={x[30],x[31],x[32],x[40],x[41],x[42],x[44],x[45],x[56],x[57],x[60],x[61],z->coarse,z->events,0,x[37]/(1+x[30])};
 for(int k=16;k<24;k++)u[14]+=x[k];
 for(int k=0;k<16;k++){
  float v=(u[k]-nmu[net*16+k])*nscale[net*16+k];
  u[k]=v>5?5:v< -5?-5:v;
 }
 float result=0;
 for(int a=net*3;a<net*3+3;a++){
  result+=nc[a];
  for(int i=0;i<16;i++){
   int j=16*a+i;float v=nb[j];
   for(int k=0;k<16;k++)v+=nw[j*16+k]*u[k];
   if(v>0)result+=v*nv[j];
  }
 }
 return lrintf(result*(1000.f/3));
}
@advance@
static int prefix(const volatile Inbox *r,int8_t *q){
 const volatile uint8_t *d=(const volatile uint8_t*)r->data;
 int p=1,rice=d[0]&1,n=0;
 for(;n<988&&p+8<=1920;n++){
  int sign=(d[p>>3]>>(p&7))&1;p++;int val=0;
  if(rice){while(val<7){int b=(d[p>>3]>>(p&7))&1;p++;if(!b)break;val++;}}
  else{for(int k=0;k<3;k++){val|=((d[p>>3]>>(p&7))&1)<<k;p++;}}
  q[n]=sign?-val:val;
 }
 return n/2;
}
static void job(int j,int h){
 volatile Inbox *r=&inbox[j];Frame *z=fr+j;Result *s=res+j;int *v=s->rc;
 int16_t (*f)[64]=h?fw_alt:fw;
 int t=now();v[6]=t-origin;int pref=prefix(r,z->q);
 advance_path(0,pref,z->q,f);
 v[17]=now()-t;
 while(!r->done&&(unsigned)(now()-origin)<65000)esp_rom_delay_us(4);
 if(!r->done)return;
 v[0]=armed;v[1]=r->cmd;v[2]=r->rate;v[7]=r->at-origin;
 s->a=esp_rom_crc32_le(0,(uint8_t*)r->data,504);
 initframe(z,(const uint8_t*)r->data);
 advance_path(pref,494,z->q,f);
 int kind=paths(z,z->q,f,signs,32,h,0,3);
 v[12]=now()-t;
 int a=now();
 if(!kind){
  advance_path(0,494,z->w,f);kind=paths(z,z->w,f,signs,32,h,1,3);
  if(kind)kind+=4;
 }
 masks4(z);v[14]=now()-a;
 a=now();v[5]=score(z,r->cmd);v[13]=now()-a;
 v[3]=kind;v[4]=kind!=0;memcpy(s->mac,z->best,59);
 v[8]=now()-origin;
 __atomic_store_n(ready5+j,1,__ATOMIC_RELEASE);
}
static void parallel_job(void *arg){
 for(;;){
  ulTaskNotifyTake(pdTRUE,portMAX_DELAY);
  int a=__atomic_load_n(&pending,__ATOMIC_ACQUIRE);
  if(a<0)continue;
  job(a,1);
  while((unsigned)(now()-origin)<65000){
   int k=__atomic_load_n(&work2,__ATOMIC_ACQUIRE);
   if(k>=0 && inbox[3-a-k].size>=240){job(3-a-k,1);break;}
   esp_rom_delay_us(4);
  }
  __atomic_store_n(&pending,-1,__ATOMIC_RELEASE);
 }
}
static void serve(int j,int budget){
 Frame *z=fr+j;Result *s=&res[j];int *v=s->rc;
 slot=j;added=0;frame_id=armed;
 uint32_t m=z->masks[0];v[9]=m;
 Request q={REQ,frame_id,m};
 int t=now();v[10]=post(clients[j],&q,8);
 while(!added&&(unsigned)(now()-t)<48000)esp_rom_delay_us(4);
 v[15]=now()-t;v[11]=added;
 if(added){
  t=now();merge4(z,m,more,4);
  advance_path(0,494,z->w,fw);
  v[4]=paths(z,z->w,fw,signs,32,0,2,9)>0;
  if(v[4])memcpy(s->mac,z->best,59);
  s->b=esp_rom_crc32_le(0,(uint8_t*)more,192);
  v[16]=now()-t;
 }
 Request fin={FIN,frame_id,v[4]};v[18]=post(clients[j],&fin,8);
}
static void launch(uint16_t seq,int active){
 memset((void*)inbox,0,sizeof(inbox));memset(res,0,sizeof(res));memset((void*)ready5,0,sizeof(ready5));armed=seq;
 Request go={0x4421,seq,7};int start=now();origin=start;work2=-1;post(dst,&go,8);
 int a=-1,b=-1,best=-1,done=0,count=0,cut=0;
 while((unsigned)(now()-start)<65000){
  for(int j=0;j<3;j++)if(inbox[j].size>=240){
   if(a<0){
    a=j;__atomic_store_n(&pending,j,__ATOMIC_RELEASE);xTaskNotifyGive(other);
   }else if(j!=a&&b<0){
    b=j;__atomic_store_n(&work2,j,__ATOMIC_RELEASE);job(j,0);
   }
  }
  done=0;count=0;best=-1;
  for(int j=0;j<3;j++){
   if(inbox[j].done)done|=1<<j;
   if(!__atomic_load_n(ready5+j,__ATOMIC_ACQUIRE))continue;
   count++;
   if(!res[j].rc[3]&&(best<0||res[j].rc[5]>res[best].rc[5]))best=j;
  }
  if(done==7&&b>=0&&ready5[b]){
   int cmd=inbox[0].cmd;
   if(count==3 || (count>=2&&best>=0&&(cmd==2||cmd==9)&&(unsigned)(now()-start)>=30000)){
    cut=now()-start;
    if(best>=0)serve(best,40000-cut);
    break;
   }
  }
  esp_rom_delay_us(5);
 }
 while(__atomic_load_n(&pending,__ATOMIC_ACQUIRE)!=-1)esp_rom_delay_us(4);
 for(int j=0;j<3;j++)if(ready5[j]&&!res[j].rc[9]){
  Request fin={FIN,seq,res[j].rc[4]};res[j].rc[18]=post(clients[j],&fin,8);
 }
 armed=0;
 for(int j=0;j<3;j++)if(ready5[j]){
  Result *r=res+j;
  printf("RES %d",j);for(int k=0;k<19;k++)printf(" %d",r->rc[k]);
  printf(" %lu %lu ",(unsigned long)r->a,(unsigned long)r->b);
  for(int k=0;k<59;k++)printf("%02x",(unsigned)r->mac[k]);
  puts("");
 }
 printf("END %d %d %d %d\n",seq,done,cut,count);
}
