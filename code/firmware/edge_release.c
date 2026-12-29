#include <stdio.h>
#include <math.h>
#include <string.h>
#include "esp_wifi.h"
#include "esp_event.h"
#include "esp_netif.h"
#include "esp_now.h"
#include "esp_timer.h"
#include "nvs_flash.h"
#include "driver/uart.h"
#include "freertos/FreeRTOS.h"
#include "freertos/task.h"
#include "esp_rom_crc.h"
#include "esp_log.h"
static const uint8_t edge[6]={0x9c,0xcc,1,0xfa,0x4a,0x3c};
typedef struct {float x,y;} Z;
static inline Z mul(Z a,Z b){return (Z){a.x*b.x-a.y*b.y,a.y*b.x+a.x*b.y};}
static inline Z conjz(Z a){return (Z){a.x,-a.y};}
static inline Z rot(float a){return (Z){cosf(a),sinf(a)};}
static const int ltf[52]={1,1,-1,-1,1,1,-1,1,-1,1,1,1,1,1,1,-1,-1,1,1,-1,1,-1,1,1,1,1,1,-1,-1,1,1,-1,1,-1,1,-1,-1,-1,-1,-1,1,1,-1,-1,1,-1,1,-1,1,1,1,1};
static const int pol[]={1,1,1,1,-1,-1,-1,1,-1,-1,-1,-1,1,1,-1,1,-1,-1,1,1,-1,1};
static int8_t raw[6144],msg[6400];static Z Y[24][52],q[128],w[128];static float L[21][48];static uint8_t trace[494][64];
static int id=0;static int8_t cache8[1008];
static void fft(void){
 float a=0,b=0;
 for(int i=0;i<256;i+=2){a+=raw[i]*raw[256+i]+raw[i+1]*raw[257+i];b+=raw[i+1]*raw[256+i]-raw[i]*raw[257+i];}
 float cf=atan2f(b,a)/128;
 Z step=rot(-cf);
 for(int j=0;j<24;j++){
  Z u=rot(-cf*(j<2?128*j:288+160*(j-2)));
  for(int i=0;i<128;i++){
   int off=j*256+2*i,rev=0;
   for(int h=0;h<7;h++)rev=(rev<<1)|((i>>h)&1);
   q[rev]=mul(u,(Z){raw[off],-raw[off+1]});u=mul(u,step);
  }
  for(int n=1;n<128;n*=2)for(int i=0;i<128;i+=2*n)for(int r=0;r<n;r++){
   Z A=q[i+r],B=mul(q[i+r+n],w[r*64/n]);
   q[i+r]=(Z){A.x+B.x,A.y+B.y};q[i+r+n]=(Z){A.x-B.x,A.y-B.y};
  }
  for(int p=0;p<52;p++)Y[j][p]=q[p<26?102+p:p-25];
 }
}
static void eq(void){
 Z H[52];for(int p=0;p<52;p++)H[p]=(Z){(Y[0][p].x+Y[1][p].x)*ltf[p],-(Y[0][p].y+Y[1][p].y)*ltf[p]};
 for(int j=0;j<21;j++){
  Z v[52];float a=0,b=0;
  for(int p=0;p<52;p++){v[p]=mul(Y[j+3][p],H[p]);if(p==5||p==19||p==32||p==46){int s=(p==46?-1:1)*pol[j+1];a+=s*v[p].x;b+=s*v[p].y;}}
  Z u=rot(-atan2f(b,a));int k=0;
  for(int p=0;p<52;p++)if(p!=5&&p!=19&&p!=32&&p!=46)L[j][k++]=-mul(u,v[p]).x;
 }
}
static int slow=0;static int mode,action,scale,rho;
static int quant(int bits){
 float max=1;
 for(int i=0;i<1008;i++){float z=fabsf(L[i/48][i%48]);if(z>max)max=z;}
 float mean=0;
 if(mode>=6){for(int i=0;i<1008;i++)mean+=fabsf(L[i/48][i%48]);mean/=1008;}
 float lim=mode==5?max*.5f:mode>=6?fminf(max,fmaxf(max*.32f,2.4f*mean)):max;
 scale=lrintf(1000*lim/max);
 float k=((1<<(bits-1))-1)/lim;
 for(int i=0;i<1008;i++){
  int val=lrintf(k*L[i/48][i%48]);if(bits==4){if(val>7)val=7;if(val< -7)val=-7;}if(bits==8)msg[i]=val;
  else if(i&1)msg[i/2]|=(val&15)<<4;else msg[i/2]=val&15;
 }
 return 1008*bits/8;
}
static int decode(void){
 float fw[64]={0},next[64];uint8_t bits[494];
 for(int i=1;i<64;i++)fw[i]=-1.e25f;
 for(int i=0;i<494;i++){
  int k=2*(i%24);float a=L[i/24][3*(k%16)+k/16],b=L[i/24][3*((k+1)%16)+(k+1)/16];
  #define AGAIN(s,p,q) do {float x=fw[(s)/2]+(p)+(q),y=fw[(s)/2+32]-(p)-(q);trace[i][s]=(s)/2+32*(y>x);next[s]=y>x?y:x;}while(0)
  AGAIN(0,+a,+b);
  AGAIN(1,-a,-b);
  AGAIN(2,+a,-b);
  AGAIN(3,-a,+b);
  AGAIN(4,-a,-b);
  AGAIN(5,+a,+b);
  AGAIN(6,-a,+b);
  AGAIN(7,+a,-b);
  AGAIN(8,-a,-b);
  AGAIN(9,+a,+b);
  AGAIN(10,-a,+b);
  AGAIN(11,+a,-b);
  AGAIN(12,+a,+b);
  AGAIN(13,-a,-b);
  AGAIN(14,+a,-b);
  AGAIN(15,-a,+b);
  AGAIN(16,+a,+b);
  AGAIN(17,-a,-b);
  AGAIN(18,+a,-b);
  AGAIN(19,-a,+b);
  AGAIN(20,-a,-b);
  AGAIN(21,+a,+b);
  AGAIN(22,-a,+b);
  AGAIN(23,+a,-b);
  AGAIN(24,-a,-b);
  AGAIN(25,+a,+b);
  AGAIN(26,-a,+b);
  AGAIN(27,+a,-b);
  AGAIN(28,+a,+b);
  AGAIN(29,-a,-b);
  AGAIN(30,+a,-b);
  AGAIN(31,-a,+b);
  AGAIN(32,-a,+b);
  AGAIN(33,+a,-b);
  AGAIN(34,-a,-b);
  AGAIN(35,+a,+b);
  AGAIN(36,+a,-b);
  AGAIN(37,-a,+b);
  AGAIN(38,+a,+b);
  AGAIN(39,-a,-b);
  AGAIN(40,+a,-b);
  AGAIN(41,-a,+b);
  AGAIN(42,+a,+b);
  AGAIN(43,-a,-b);
  AGAIN(44,-a,+b);
  AGAIN(45,+a,-b);
  AGAIN(46,-a,-b);
  AGAIN(47,+a,+b);
  AGAIN(48,-a,+b);
  AGAIN(49,+a,-b);
  AGAIN(50,-a,-b);
  AGAIN(51,+a,+b);
  AGAIN(52,+a,-b);
  AGAIN(53,-a,+b);
  AGAIN(54,+a,+b);
  AGAIN(55,-a,-b);
  AGAIN(56,+a,-b);
  AGAIN(57,-a,+b);
  AGAIN(58,+a,+b);
  AGAIN(59,-a,-b);
  AGAIN(60,-a,+b);
  AGAIN(61,+a,-b);
  AGAIN(62,-a,-b);
  AGAIN(63,+a,+b);
  #undef AGAIN
  memcpy(fw,next,sizeof(fw));
 }
 int st=0;for(int i=493;i>=0;i--){bits[i]=st&1;st=trace[i][st];}
 for(int i=0;i<7;i++)st=(st<<1)|bits[i];
 memset(msg,0,59);
 for(int i=7;i<488;i++){
  int fb=((st>>6)^(st>>3))&1;st=((st<<1)&126)|fb;
  if(i>=16)msg[(i-16)/8]|=(bits[i]^fb)<<(i%8);
 }
 return 59;
}
static int cut(int c){
 action=c;mode=c;scale=rho=-1;
 if(c==0){memcpy(msg,raw,6144);return 6144;}
 fft();
 if(c==1){
  float mx=1;
  for(int j=0;j<24;j++)for(int p=0;p<52;p++){Z v=Y[j][p];mx=fmaxf(mx,fmaxf(fabsf(v.x),fabsf(v.y)));}
  for(int j=0;j<24;j++)for(int p=0;p<52;p++){Z v=Y[j][p];msg[104*j+2*p]=lrintf(v.x*127/mx);msg[104*j+2*p+1]=lrintf(v.y*127/mx);}
  return 2496;
 }
 eq();
 if(c==9){
  float a=0,b=0,e=0,f=0;
  for(int i=0;i<256;i+=2){
    float x=raw[i],y=raw[i+1],u=raw[i+256],v=raw[i+257];
    a+=x*u+y*v;b+=x*v-y*u;e+=x*x+y*y;f+=u*u+v*v;
  }
  rho=lrintf(1000*sqrtf((a*a+b*b)/(1+e*f)));
  action=c=(rho<300||slow)?4:9;
 }
 if(c==4){return decode();}
 if(c>=6){mode=3;quant(8);memcpy(cache8,msg,1008);}
 return quant(c==2?8:4);
}
typedef struct {uint32_t key;uint16_t id;uint8_t pos,total;uint8_t data[240];} packet;
static const uint8_t dst[6]={255,255,255,255,255,255};
static volatile int txdone,txok;
static void txcb(const esp_now_send_info_t *t,esp_now_send_status_t v){txok+=v==ESP_NOW_SEND_SUCCESS;txdone++;}

#define now() ((int)esp_timer_get_time())
#define TAG 0x61ae
#define REQ 0x531a
#define FIN 0x531b
#define ADD 0x61af
typedef struct {uint16_t magic,seq; uint8_t op,part;uint16_t elapsed;int8_t data[240];} Frag;
typedef struct {uint16_t magic,seq;uint32_t mask;} Request;
static volatile int sent,req,frame_id,added;
static volatile uint32_t requested;
static int8_t more[240];
static int16_t (*fw)[64];
static int8_t signs[128][2];

static float weights[65];


static volatile int release_id,finished,finish_ok,rounds,dsp_done,dsp_sig,armed;
static volatile unsigned tbegin;
static TaskHandle_t receiver_task,analysis_task;
static int me=-1;
static const uint8_t clients[3][6]={{0xac,0xa7,4,0xe3,0xa9,0xf0},{0x44,0x1b,0xf6,0xff,0xb9,0xf8},{0x7c,0xe8,0xb1,0xa3,0xa8,0xf4}};
static int slot;
typedef struct {int size,part,rate,cmd,at,elapsed,done;int8_t data[504];} Inbox;
static volatile Inbox inbox[3];
static void listen5(const esp_now_recv_info_t *info,const uint8_t *v,int n){
 if(n<9||n>248)return;
 int j=0;while(j<3&&memcmp(info->src_addr,clients[j],6))j++;
 if(j==3)return;
 Frag p;memcpy(&p,v,n);
 if(p.seq!=armed)return;
 if(p.magic==ADD){
  if(j==slot&&p.seq==frame_id&&n==200){memcpy(more,p.data,192);added=1;}return;
 }
 if(p.magic!=TAG)return;
 volatile Inbox *u=inbox+j;
 if(u->done||p.part!=u->part||u->size+n-8>504)return;
 if(!p.part){u->rate=info->rx_ctrl->rate;u->cmd=p.op;}
 memcpy((void*)(u->data+u->size),p.data,n-8);u->size+=n-8;u->part++;
 if(u->size==(u->cmd==4?59:504)){u->at=now();u->elapsed=p.elapsed;u->done=1;}
}
static void radio5(const esp_now_recv_info_t *info,const uint8_t *v,int n){
 if(n!=8||memcmp(info->src_addr,edge,6))return;
 Request q;memcpy(&q,v,8);
 if(q.seq!=id)return;
 if(q.magic==0x4421 && (q.mask&(1u<<me))){release_id=q.seq;return;}
 if(q.magic==REQ&&q.mask<(1u<<21)&&__builtin_popcount(q.mask)==4){requested=q.mask;req=1;}
 if(q.magic==FIN){finished=(unsigned)now()-tbegin;finish_ok=q.mask;req=2;}
 if(receiver_task)xTaskNotifyGive(receiver_task);
}
static void background(void *unused){
 for(;;){
  ulTaskNotifyTake(pdTRUE,portMAX_DELAY);
  uint32_t z=0;
  for(int j=0;j<rounds;j++){
    fft();
    for(int a=0;a<24;a++)for(int k=0;k<52;k++){Z v=Y[a][k];z+=(uint32_t)(v.x*v.x+v.y*v.y);}
  }
  dsp_sig=z;dsp_done=(unsigned)now()-tbegin;xTaskNotifyGive(receiver_task);
 }
}
static void completed(const esp_now_send_info_t *t,esp_now_send_status_t v){sent=v==ESP_NOW_SEND_SUCCESS?1:-1;if(receiver_task)xTaskNotifyGive(receiver_task);}
static void sendcb(const esp_now_send_info_t *t,esp_now_send_status_t v){txcb(t,v);completed(t,v);}
static int post(const uint8_t *addr,const void *p,int n){
 sent=0;if(esp_now_send(addr,p,n)!=ESP_OK)return 0;
 unsigned start=now();while(!sent&&(unsigned)(now()-start)<40000){if(receiver_task)ulTaskNotifyTake(pdTRUE,1);else esp_rom_delay_us(5);}
 return sent==1;
}
#include "hint.h"
#include "residual.h"
#include "net.h"
typedef struct {int rc[19];uint32_t a,b;uint8_t mac[59];} Result;
static Result res[3];static Frame fr[3];
static int16_t (*fw_alt)[64];
static int origin;static TaskHandle_t other;
static volatile int pending=-1,ready5[3],work2;
static int rawscore(Frame *z,int cmd){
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
static __attribute__((optimize("O3"),noinline)) void advance_path(int start,int end,const int8_t *metric,int16_t (*fw)[64]){
 if(!start)for(int j=0;j<64;j++)fw[0][j]=j?-20000:0;
 for(int i=start;i<end;i++){
  int a=metric[2*i],b=metric[2*i+1];

  int16_t *u=fw[i],*v=fw[i+1];
  #define FAST(j,d) do{int p=u[j],r=u[32+(j)],z=(d);v[2*(j)]=p+z>r-z?p+z:r-z;v[2*(j)+1]=p-z>r+z?p-z:r+z;}while(0)
 FAST(0,+a+b);
 FAST(1,+a-b);
 FAST(2,-a-b);
 FAST(3,-a+b);
 FAST(4,-a-b);
 FAST(5,-a+b);
 FAST(6,+a+b);
 FAST(7,+a-b);
 FAST(8,+a+b);
 FAST(9,+a-b);
 FAST(10,-a-b);
 FAST(11,-a+b);
 FAST(12,-a-b);
 FAST(13,-a+b);
 FAST(14,+a+b);
 FAST(15,+a-b);
 FAST(16,-a+b);
 FAST(17,-a-b);
 FAST(18,+a-b);
 FAST(19,+a+b);
 FAST(20,+a-b);
 FAST(21,+a+b);
 FAST(22,-a+b);
 FAST(23,-a-b);
 FAST(24,-a+b);
 FAST(25,-a-b);
 FAST(26,+a-b);
 FAST(27,+a+b);
 FAST(28,+a-b);
 FAST(29,+a+b);
 FAST(30,-a+b);
 FAST(31,-a-b);
  #undef FAST
 }
}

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
#include "decide_release.h"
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
static void serve(int j){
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
 int a=-1,b=-1,best=-1,done=0,count=0,cut=0,wait=0;
 memset(record,0,sizeof(record));
 while((unsigned)(now()-start)<65000){
  for(int j=0;j<3;j++)if(inbox[j].size>=240){
   if(a<0){
    a=j;__atomic_store_n(&pending,j,__ATOMIC_RELEASE);xTaskNotifyGive(other);
   }else if(j!=a&&b<0){
    b=j;__atomic_store_n(&work2,j,__ATOMIC_RELEASE);job(j,0);
   }
  }
  done=0;count=0;int mask=0;
  for(int j=0;j<3;j++){
   if(inbox[j].done)done|=1<<j;
   if(__atomic_load_n(ready5+j,__ATOMIC_ACQUIRE)){mask|=1<<j;count++;}
  }
  if(done==7&&b>=0&&(mask&(1<<b))&&count>=2){
   int cmd=inbox[0].cmd,stamp=now()-start;
   int fixed=(cmd==2);
   if(count==3 || (fixed?stamp>=30000:(!wait||(stamp>=wait_until)))){
    best=decision(cmd,mask,stamp,count==2&&!wait);
    if(best==-2)wait=1;
    else{
     cut=now()-start;
     if(best>=0){
      int n=active>>2,left=active&3;
      int policy=(cmd==2?0:cmd==5?1:cmd==7?2:cmd==6?4:3);
      int opportunity=(cmd==10)?release_price[n*4+left]:(cmd==8)?unit_price[n*4+left]:price[((inbox[0].rate==0)*6+policy)*52+n*4+left];
      int reward=(cmd==2?res[best].rc[5]:record[8]);
      if(left && (left>=n || reward>=opportunity))serve(best);
     }
     break;
    }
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
  printf("RES %d %d",j,fr[j].events);for(int k=0;k<19;k++)printf(" %d",r->rc[k]);
  printf(" %d %lu %lu ",inbox[j].elapsed,(unsigned long)r->a,(unsigned long)r->b);
  for(int k=0;k<59;k++)printf("%02x",(unsigned)r->mac[k]);
  puts("");
 }
 printf("END %d %d %d %d",seq,done,cut,count);for(int k=0;k<10;k++)printf(" %d",record[k]);puts("");
}
static void perform(int m){(void)cut(m);}
void app_main(void){
 ESP_ERROR_CHECK(nvs_flash_init());ESP_ERROR_CHECK(esp_netif_init());ESP_ERROR_CHECK(esp_event_loop_create_default());
 wifi_init_config_t cfg=WIFI_INIT_CONFIG_DEFAULT();cfg.nvs_enable=0;
 ESP_ERROR_CHECK(esp_wifi_init(&cfg));ESP_ERROR_CHECK(esp_wifi_set_storage(WIFI_STORAGE_RAM));
 ESP_ERROR_CHECK(esp_wifi_set_mode(WIFI_MODE_STA));ESP_ERROR_CHECK(esp_wifi_start());
 ESP_ERROR_CHECK(esp_wifi_set_ps(WIFI_PS_NONE));ESP_ERROR_CHECK(esp_wifi_set_channel(6,WIFI_SECOND_CHAN_NONE));
 ESP_ERROR_CHECK(esp_wifi_set_max_tx_power(24));
 uint8_t mac[6];ESP_ERROR_CHECK(esp_wifi_get_mac(WIFI_IF_STA,mac));ESP_ERROR_CHECK(esp_now_init());
 for(int i=0;i<3;i++){if(!memcmp(mac,clients[i],6))me=i;}
 bool send=me>=0;
 if(send){
   receiver_task=xTaskGetCurrentTaskHandle();vTaskPrioritySet(NULL,5);
   BaseType_t rc5=xTaskCreatePinnedToCore(background,"spectrum",4096,NULL,2,&analysis_task,xPortGetCoreID());assert(rc5==pdPASS);
 }
 if(send){ESP_ERROR_CHECK(esp_now_register_recv_cb(radio5));
  esp_now_peer_info_t peer={.channel=6,.ifidx=WIFI_IF_STA};memcpy(peer.peer_addr,edge,6);
  ESP_ERROR_CHECK(esp_now_add_peer(&peer));esp_now_rate_config_t rc={.phymode=WIFI_PHY_MODE_11G,.rate=WIFI_PHY_RATE_6M};
  ESP_ERROR_CHECK(esp_now_set_peer_rate_config(edge,&rc));ESP_ERROR_CHECK(esp_now_register_send_cb(completed));
 }else if(!memcmp(mac,edge,6)){ESP_ERROR_CHECK(esp_now_register_recv_cb(listen5));
  esp_now_peer_info_t peer={.channel=6,.ifidx=WIFI_IF_STA};memcpy(peer.peer_addr,dst,6);
  ESP_ERROR_CHECK(esp_now_add_peer(&peer));esp_now_rate_config_t rc={.phymode=WIFI_PHY_MODE_11G,.rate=WIFI_PHY_RATE_6M};
  ESP_ERROR_CHECK(esp_now_set_peer_rate_config(dst,&rc));for(int i=0;i<3;i++){memcpy(peer.peer_addr,clients[i],6);ESP_ERROR_CHECK(esp_now_add_peer(&peer));
  ESP_ERROR_CHECK(esp_now_set_peer_rate_config(clients[i],&rc));}ESP_ERROR_CHECK(esp_now_register_send_cb(sendcb));
  fw=malloc(495*64*sizeof(int16_t));assert(fw);
  fw_alt=malloc(495*64*sizeof(int16_t));
  if(fw_alt && xTaskCreatePinnedToCore(parallel_job,"parallel",6144,NULL,5,&other,1)!=pdPASS)other=NULL;
  for(int r=0;r<128;r++){signs[r][0]=1-2*__builtin_parity(r&0155);signs[r][1]=1-2*__builtin_parity(r&0117);}
  for(int i=0;i<65;i++)weights[i]=expf(-i*.25f);
  }else return;
 for(int i=0;i<128;i++)w[i]=rot(-6.28318530718f*i/128);
 ESP_ERROR_CHECK(uart_driver_install(0,12288,0,0,NULL,0));ESP_ERROR_CHECK(uart_set_baudrate(0,921600));
 setvbuf(stdout,NULL,_IONBF,0);printf("NODE %d\n",send);
 while(1){
  uint8_t ch;
  if(uart_read_bytes(0,&ch,1,50)!=1)continue;
  if(ch=='?'){printf("NODE %d\n",send);continue;}
  if(!send){
   if(ch=='T'){
    if(uart_read_bytes(0,service,sizeof(service),500)==sizeof(service))printf("CLOCK %lu\n",(unsigned long)esp_rom_crc32_le(0,(uint8_t*)service,sizeof(service)));
    continue;
   }
   if(ch=='D'){printf("ADAPT %d %d\n",other!=NULL,(int)esp_get_free_heap_size());continue;}
   if(ch=='B'){
    uint32_t cmd[2];if(uart_read_bytes(0,cmd,8,100)!=8||cmd[0]<1000000||(cmd[1]!=8&&cmd[1]!=24))continue;
    ESP_ERROR_CHECK(esp_wifi_set_max_tx_power(cmd[1]));
    int8_t power=0;esp_wifi_get_max_tx_power(&power);
    int prev=txdone,ok=txok,acc=0;
    for(int j=0;j<20;j++){
      uint32_t seq=cmd[0]+j,m[4]={0x5436314d,seq,seq^0xa5c12b3du,0x49f28361};
      if(esp_now_send(dst,(uint8_t*)m,16)==ESP_OK)acc++;
      esp_rom_delay_us(660);
    }
    for(int j=0;j<10&&txdone-prev<acc;j++)vTaskDelay(1);
    printf("SENT %lu %d %d %d %d\n",(unsigned long)cmd[0],acc,txdone-prev,txok-ok,power);
    continue;
   }
   if(ch=='A'){uint16_t a[2];if(uart_read_bytes(0,a,4,100)==4&&a[0]&&a[1]>=4&&a[1]<=51)launch(a[0],a[1]);}
   continue;
  }
  if(ch=='S'||ch=='H'){
    int low=(ch=='S');
    esp_now_rate_config_t cfg2={.phymode=low?WIFI_PHY_MODE_11B:WIFI_PHY_MODE_11G,.rate=low?WIFI_PHY_RATE_1M_L:WIFI_PHY_RATE_6M};
    esp_err_t res=esp_now_set_peer_rate_config(edge,&cfg2);
    if(res==ESP_OK){slow=low;}
    printf("SPEED %d %d\n",slow,res);continue;
  }
  if(ch=='F'){
    int n=uart_read_bytes(0,raw,sizeof(raw),1000);
    printf("INPUT %d %lu\n",n,(unsigned long)esp_rom_crc32_le(0,(const uint8_t*)raw,n));continue;
  }
  if(ch=='P'){
    uint16_t a[3];if(uart_read_bytes(0,a,6,100)!=6||a[1]>9||a[2]>12)continue;
    release_id=0;id=a[0];rounds=a[2];printf("READY %d %d\n",id,me);
    unsigned st=now();while(release_id!=id&&(unsigned)(now()-st)<1200000)esp_rom_delay_us(15);
    if(release_id==id)perform(a[1]);else puts("MISSED");
  }
 }
}



