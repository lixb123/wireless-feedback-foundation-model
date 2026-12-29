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
static volatile int sent,req,frame_id,op,len,added;
static volatile uint32_t requested;
static int8_t initial[1008],more[240];
static int16_t (*fw)[64];
static int8_t signs[128][2],metric[988];
static uint8_t bits0[494];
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
static int crcok(void){uint32_t z;memcpy(&z,msg+55,4);return z==esp_rom_crc32_le(0,(uint8_t*)msg,55);}
static int loc(int i){int k=i%48;return (i/48)*48+3*(k%16)+k/16;}
static void first_decode(void){
 for(int j=0;j<988;j++){
  int t=loc(j);int v=((uint8_t)initial[t/2]>>(4*(t%2)))&15;
  metric[j]=v>=8?v-16:v;
 }
 for(int j=0;j<64;j++)fw[0][j]=j?-20000:0;
 for(int i=0;i<494;i++){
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
 int st=0;for(int i=493;i>=0;i--){
  bits0[i]=st&1;
  int d=signs[st][0]*metric[2*i]+signs[st][1]*metric[2*i+1];
  st>>=1;if(fw[i][st+32]-d>fw[i][st]+d)st+=32;
 }
 for(int i=0;i<7;i++)st=(st<<1)|bits0[i];
 memset(msg,0,59);
 for(int i=7;i<488;i++){
  int fb=((st>>6)^(st>>3))&1;st=((st<<1)&126)|fb;
  if(i>=16)msg[(i-16)/8]|=(bits0[i]^fb)<<(i%8);
 }
}
static float amb[21];static int ties,near2,near4,n2[21];
#include "propose.h"
#include "params.h"
#include "hint.h"
static uint8_t packed504[504];
static uint8_t sep[2][988];
static int8_t sym[2][988];
static float row[2][NM][NF];
static float common[2][3][16];
static __attribute__((optimize("O3"),noinline)) int score_joint(float *x,int trial,int h,int num){
 float total=0;
 float vec[NF];
 for(int i=num?23:0;i<NF;i++){
  float t=(x[i]-mu[i])*inv[i];vec[i]=t< -5?-5:t>5?5:t;
 }
 for(int k=trial*3;k<trial*3+3;k++){
  float y[16],*base=common[h][k-trial*3];
  if(!num){
   for(int i=0;i<16;i++){
    float z=p1[k*16+i];const float *w=&p0[(k*16+i)*NF];
    for(int j=0;j<23;j++)z+=w[j]*vec[j];
    base[i]=z;
   }
  }
  for(int i=0;i<16;i++){
   float z=base[i];const float *w=&p0[(k*16+i)*NF];
   for(int j=23;j<NF;j++)z+=w[j]*vec[j];
   y[i]=z>0?z:0;
  }
  float s=p5[k];
  for(int i=0;i<8;i++){
   float z=p3[k*8+i];const float *w=&p2[(k*8+i)*16];
   for(int j=0;j<16;j++)z+=w[j]*y[j];
   if(z>0)s+=z*p4[k*8+i];
  }
  total+=s;
 }
 return lrintf(total*(10000.0f/3));
}
static __attribute__((optimize("O3"),noinline)) uint32_t select_blocks(int weak){
 float val[21]={0};ties=near2=near4=0;memset(n2,0,sizeof(n2));
 if(weak){
  for(int i=0;i<1008;i++){
    int v=((uint8_t)initial[i/2]>>(4*(i%2)))&15;
    val[i/48]-=abs(v>=8?v-16:v);
  }
 }else{
  int back[64],nxt[64];
  for(int s=0;s<64;s++)back[s]=s?-20000:0;
  for(int i=493;i>=0;i--){
    int a=metric[2*i],b=metric[2*i+1];
    int pp=-60000,pn=-60000,np=-60000,nn=-60000;
    const int16_t *z=fw[i];
    #define MAXIMUM(a,b) ((a)>(b)?(a):(b))
    #define PAIR(s,d,u,v) do { \
       int m=back[2*(s)],n=back[2*(s)+1]; \
       int x=m+(d),y=n-(d),w=m-(d),t=n+(d); \
       nxt[s]=MAXIMUM(x,y);nxt[(s)+32]=MAXIMUM(w,t); \
       int f=z[s],g=z[(s)+32]; \
       u=MAXIMUM(u,MAXIMUM(x+f,t+g));v=MAXIMUM(v,MAXIMUM(y+f,w+g)); \
    } while(0)
    PAIR(0,a+b,pp,nn);
    PAIR(1,a-b,pn,np);
    PAIR(2,-a-b,nn,pp);
    PAIR(3,-a+b,np,pn);
    PAIR(4,-a-b,nn,pp);
    PAIR(5,-a+b,np,pn);
    PAIR(6,a+b,pp,nn);
    PAIR(7,a-b,pn,np);
    PAIR(8,a+b,pp,nn);
    PAIR(9,a-b,pn,np);
    PAIR(10,-a-b,nn,pp);
    PAIR(11,-a+b,np,pn);
    PAIR(12,-a-b,nn,pp);
    PAIR(13,-a+b,np,pn);
    PAIR(14,a+b,pp,nn);
    PAIR(15,a-b,pn,np);
    PAIR(16,-a+b,np,pn);
    PAIR(17,-a-b,nn,pp);
    PAIR(18,a-b,pn,np);
    PAIR(19,a+b,pp,nn);
    PAIR(20,a-b,pn,np);
    PAIR(21,a+b,pp,nn);
    PAIR(22,-a+b,np,pn);
    PAIR(23,-a-b,nn,pp);
    PAIR(24,-a+b,np,pn);
    PAIR(25,-a-b,nn,pp);
    PAIR(26,a-b,pn,np);
    PAIR(27,a+b,pp,nn);
    PAIR(28,a-b,pn,np);
    PAIR(29,a+b,pp,nn);
    PAIR(30,-a+b,np,pn);
    PAIR(31,-a-b,nn,pp);
    #undef PAIR
    memcpy(back,nxt,sizeof(back));
    int u=abs(MAXIMUM(pp,pn)-MAXIMUM(np,nn));
    int v=abs(MAXIMUM(pp,np)-MAXIMUM(pn,nn));
    sep[0][2*i]=u>100?100:u;sep[0][2*i+1]=v>100?100:v;
    ties+=(u==0)+(v==0);near2+=(u<=4)+(v<=4);near4+=(u<=8)+(v<=8);
    n2[i/24]+=(u<=4)+(v<=4);
    if(u<=64)val[i/24]+=weights[u];
    if(v<=64)val[i/24]+=weights[v];
    #undef MAXIMUM
  }
 }
 memcpy(amb,val,sizeof(val));uint32_t mask=0;
 for(int j=0;j<4;j++){
   int k=0;for(int i=1;i<21;i++){if(val[i]>val[k])k=i;}
   mask|=1u<<k;val[k]=-1e6;
 }
 return mask;
}
typedef struct {int rc[19];uint32_t a,b;uint8_t mac[59];} Result;
static Result res[3];

static int launch_time;static TaskHandle_t other;static volatile int pending=-1;
static void analyze(int j){
 volatile Inbox *u=inbox+j;Result *r=res+j;int *v=r->rc;
 int t=now();v[17]=t-u->at;v[6]=t-launch_time;v[7]=u->at-launch_time;
 memcpy(initial,(const void*)u->data,504);first_decode();
 v[0]=armed;v[1]=u->cmd;v[2]=u->rate;v[3]=v[4]=crcok();v[12]=now()-t;
 memcpy(r->mac,msg,59);r->a=esp_rom_crc32_le(0,(uint8_t*)initial,504);
 t=now();unsigned mask=select_blocks(0);v[9]=mask;v[14]=now()-t;
 t=now();
 if(u->cmd==3){int n=0;for(int i=0;i<988;i++)n+=abs(metric[i])>=2;v[8]=v[5]=n;v[13]=now()-t;return;}
 if(u->cmd==5){float u0=0;for(int i=0;i<21;i++)if(!(mask&(1<<i)))u0+=amb[i];v[5]=-lrintf(u0*10000);v[13]=now()-t;return;}
 const int h=0;int st=0;
 for(int i=0;i<988;i++){
   if(!(i&1))st=(2*st+bits0[i/2])&127;
   sym[h][i]=signs[st][i%2];
 }
 uint32_t masks[NM];propose(metric,sym[h],sep[h],amb,masks,row[h]);
 int trial=u->cmd==7?1:u->cmd==1?2:0;
 int num=u->cmd==8?1:NM;
 for(int i=0;i<num;i++){
    int n=score_joint(row[h][i],trial,h,i);
    if(i==0||n>v[5]){v[5]=n;v[9]=masks[i];v[8]=i;}
 }
 v[13]=now()-t;
}
static uint8_t bits0_alt[494];static int8_t metric_alt[988],initial_alt[504],msg_alt[59];static int16_t (*fw_alt)[64];
static int crcok_alt(void){uint32_t z;memcpy(&z,msg_alt+55,4);return z==esp_rom_crc32_le(0,(uint8_t*)msg_alt,55);}
static void first_decode_alt(void){
 for(int j=0;j<988;j++){
  int t=loc(j);int v=((uint8_t)initial_alt[t/2]>>(4*(t%2)))&15;
  metric_alt[j]=v>=8?v-16:v;
 }
 for(int j=0;j<64;j++)fw_alt[0][j]=j?-20000:0;
 for(int i=0;i<494;i++){
  int a=metric_alt[2*i],b=metric_alt[2*i+1];

  int16_t *u=fw_alt[i],*v=fw_alt[i+1];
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
 int st=0;for(int i=493;i>=0;i--){
  bits0_alt[i]=st&1;
  int d=signs[st][0]*metric_alt[2*i]+signs[st][1]*metric_alt[2*i+1];
  st>>=1;if(fw_alt[i][st+32]-d>fw_alt[i][st]+d)st+=32;
 }
 for(int i=0;i<7;i++)st=(st<<1)|bits0_alt[i];
 memset(msg_alt,0,59);
 for(int i=7;i<488;i++){
  int fb=((st>>6)^(st>>3))&1;st=((st<<1)&126)|fb;
  if(i>=16)msg_alt[(i-16)/8]|=(bits0_alt[i]^fb)<<(i%8);
 }
}
static float amb_alt[21];static int ties_alt,near2_alt,near4_alt,n2_alt[21];
static __attribute__((optimize("O3"),noinline)) uint32_t select_blocks_alt(int weak){
 float val[21]={0};ties_alt=near2_alt=near4_alt=0;memset(n2_alt,0,sizeof(n2_alt));
 if(weak){
  for(int i=0;i<1008;i++){
    int v=((uint8_t)initial_alt[i/2]>>(4*(i%2)))&15;
    val[i/48]-=abs(v>=8?v-16:v);
  }
 }else{
  int back[64],nxt[64];
  for(int s=0;s<64;s++)back[s]=s?-20000:0;
  for(int i=493;i>=0;i--){
    int a=metric_alt[2*i],b=metric_alt[2*i+1];
    int pp=-60000,pn=-60000,np=-60000,nn=-60000;
    const int16_t *z=fw_alt[i];
    #define MAXIMUM(a,b) ((a)>(b)?(a):(b))
    #define PAIR(s,d,u,v) do { \
       int m=back[2*(s)],n=back[2*(s)+1]; \
       int x=m+(d),y=n-(d),w=m-(d),t=n+(d); \
       nxt[s]=MAXIMUM(x,y);nxt[(s)+32]=MAXIMUM(w,t); \
       int f=z[s],g=z[(s)+32]; \
       u=MAXIMUM(u,MAXIMUM(x+f,t+g));v=MAXIMUM(v,MAXIMUM(y+f,w+g)); \
    } while(0)
    PAIR(0,a+b,pp,nn);
    PAIR(1,a-b,pn,np);
    PAIR(2,-a-b,nn,pp);
    PAIR(3,-a+b,np,pn);
    PAIR(4,-a-b,nn,pp);
    PAIR(5,-a+b,np,pn);
    PAIR(6,a+b,pp,nn);
    PAIR(7,a-b,pn,np);
    PAIR(8,a+b,pp,nn);
    PAIR(9,a-b,pn,np);
    PAIR(10,-a-b,nn,pp);
    PAIR(11,-a+b,np,pn);
    PAIR(12,-a-b,nn,pp);
    PAIR(13,-a+b,np,pn);
    PAIR(14,a+b,pp,nn);
    PAIR(15,a-b,pn,np);
    PAIR(16,-a+b,np,pn);
    PAIR(17,-a-b,nn,pp);
    PAIR(18,a-b,pn,np);
    PAIR(19,a+b,pp,nn);
    PAIR(20,a-b,pn,np);
    PAIR(21,a+b,pp,nn);
    PAIR(22,-a+b,np,pn);
    PAIR(23,-a-b,nn,pp);
    PAIR(24,-a+b,np,pn);
    PAIR(25,-a-b,nn,pp);
    PAIR(26,a-b,pn,np);
    PAIR(27,a+b,pp,nn);
    PAIR(28,a-b,pn,np);
    PAIR(29,a+b,pp,nn);
    PAIR(30,-a+b,np,pn);
    PAIR(31,-a-b,nn,pp);
    #undef PAIR
    memcpy(back,nxt,sizeof(back));
    int u=abs(MAXIMUM(pp,pn)-MAXIMUM(np,nn));
    int v=abs(MAXIMUM(pp,np)-MAXIMUM(pn,nn));
    sep[1][2*i]=u>100?100:u;sep[1][2*i+1]=v>100?100:v;
    ties_alt+=(u==0)+(v==0);near2_alt+=(u<=4)+(v<=4);near4_alt+=(u<=8)+(v<=8);
    n2_alt[i/24]+=(u<=4)+(v<=4);
    if(u<=64)val[i/24]+=weights[u];
    if(v<=64)val[i/24]+=weights[v];
    #undef MAXIMUM
  }
 }
 memcpy(amb_alt,val,sizeof(val));uint32_t mask=0;
 for(int j=0;j<4;j++){
   int k=0;for(int i=1;i<21;i++){if(val[i]>val[k])k=i;}
   mask|=1u<<k;val[k]=-1e6;
 }
 return mask;
}
static void analyze_alt(int j){
 volatile Inbox *u=inbox+j;Result *r=res+j;int *v=r->rc;
 int t=now();v[17]=t-u->at;v[6]=t-launch_time;v[7]=u->at-launch_time;
 memcpy(initial_alt,(const void*)u->data,504);first_decode_alt();
 v[0]=armed;v[1]=u->cmd;v[2]=u->rate;v[3]=v[4]=crcok_alt();v[12]=now()-t;
 memcpy(r->mac,msg_alt,59);r->a=esp_rom_crc32_le(0,(uint8_t*)initial_alt,504);
 t=now();unsigned mask=select_blocks_alt(0);v[9]=mask;v[14]=now()-t;
 t=now();
 if(u->cmd==3){int n=0;for(int i=0;i<988;i++)n+=abs(metric_alt[i])>=2;v[8]=v[5]=n;v[13]=now()-t;return;}
 if(u->cmd==5){float u0=0;for(int i=0;i<21;i++)if(!(mask&(1<<i)))u0+=amb_alt[i];v[5]=-lrintf(u0*10000);v[13]=now()-t;return;}
 const int h=1;int st=0;
 for(int i=0;i<988;i++){
   if(!(i&1))st=(2*st+bits0_alt[i/2])&127;
   sym[h][i]=signs[st][i%2];
 }
 uint32_t masks[NM];propose(metric_alt,sym[h],sep[h],amb_alt,masks,row[h]);
 int trial=u->cmd==7?1:u->cmd==1?2:0;
 int num=u->cmd==8?1:NM;
 for(int i=0;i<num;i++){
    int n=score_joint(row[h][i],trial,h,i);
    if(i==0||n>v[5]){v[5]=n;v[9]=masks[i];v[8]=i;}
 }
 v[13]=now()-t;
}

static volatile int primary_id=-1,final_job=-1;
static void parallel_job(void *arg){
 for(;;){
  ulTaskNotifyTake(pdTRUE,portMAX_DELAY);
  int j=__atomic_load_n(&pending,__ATOMIC_ACQUIRE);
  analyze_alt(j);
  while((unsigned)(now()-launch_time)<70000){
    int k=__atomic_load_n(&primary_id,__ATOMIC_ACQUIRE);
    if(k>=0 && inbox[3-j-k].done){
      int last=3-j-k;
      analyze_alt(last);final_job=last;break;
    }
    esp_rom_delay_us(5);
  }
  __atomic_store_n(&pending,-1,__ATOMIC_RELEASE);
 }
}
static void finish5(int j,int take){
 slot=j;Result *r=res+j;int *v=r->rc;added=0;frame_id=armed;
 if(take){
  memcpy(initial,(const void*)inbox[j].data,504);unsigned mask=v[9];
  Request q={REQ,frame_id,mask};int t=now();v[10]=post(clients[j],&q,8);
  while(!added&&(unsigned)(now()-t)<50000)esp_rom_delay_us(5);
  v[15]=now()-t;v[11]=added;
  if(added){
   t=now();int k=0;
   for(int a=0;a<21;a++)for(int i=0;i<48;i++){
    int idx=48*a+i,b=((uint8_t)initial[idx/2]>>(4*(idx%2)))&15;
    L[a][i]=(mask&(1u<<a))?more[k++]:(b>=8?b-16:b)*(127.f/7.f);
   }
   decode();v[16]=now()-t;v[4]=crcok();memcpy(r->mac,msg,59);
   r->b=esp_rom_crc32_le(0,(uint8_t*)more,192);
  }
 }else v[9]=0;
 Request fin={FIN,frame_id,v[4]};v[18]=post(clients[j],&fin,8);
}
static void launch(uint16_t seq,int active){
 memset((void*)inbox,0,sizeof(inbox));memset(res,0,sizeof(res));armed=seq;
 Request go={0x4421,seq,active};int start=now();post(dst,&go,8);

 primary_id=-1;final_job=-1;launch_time=start;
 int done=0,mode=-1;
 while(done!=7 && (unsigned)(now()-start)<70000){
  int j=-1,ready=0;
  for(int i=0;i<3;i++)if(inbox[i].done){
    ready|=1<<i;
    if(!(done&(1<<i)) && (j<0||inbox[i].at<inbox[j].at))j=i;
  }
  if(j<0){esp_rom_delay_us(5);continue;}
  mode=inbox[j].cmd;
  if(mode==2 && ready!=7){esp_rom_delay_us(5);continue;}
  done|=1<<j;
  if(mode!=2&&mode!=6&&other&&done==(1<<j)){
    __atomic_store_n(&pending,j,__ATOMIC_RELEASE);xTaskNotifyGive(other);
  }else if(mode!=2&&mode!=6&&other){
    __atomic_store_n(&primary_id,j,__ATOMIC_RELEASE);
    analyze(j);break;
  }else analyze(j);
 }
 while(__atomic_load_n(&pending,__ATOMIC_ACQUIRE)!=-1)esp_rom_delay_us(5);
 if(final_job>=0)done|=1<<final_job;
 int best=-1,high=0;
 for(int j=0;j<3;j++)if(done&(1<<j)){
  int *v=res[j].rc;
  if(!v[3]&&(best<0||v[5]>high)){best=j;high=v[5];}
 }
 if(done==7 && best>=0)finish5(best,1);
 for(int j=0;j<3;j++)if((done&(1<<j))&&(done!=7||j!=best))finish5(j,0);
 armed=0;
 for(int i=0;i<3;i++)if(done&(1<<i)){
   Result *r=res+i;
   printf("RES %d",i);for(int k=0;k<19;k++)printf(" %d",r->rc[k]);
   printf(" %lu %lu ",(unsigned long)r->a,(unsigned long)r->b);
   for(int k=0;k<59;k++)printf("%02x",(unsigned)r->mac[k]);
   puts("");
 }
 printf("END %d %d\n",seq,done);
}
static void perform(int mode5){
 req=0;requested=0;finished=0;finish_ok=-1;dsp_done=0;
 int op5=((mode5==5||mode5==9)&&rounds<3)?4:mode5;
 unsigned start=now();tbegin=start;xTaskNotifyGive(analysis_task);
 int n=cut(op5==4?4:6);
 if(op5!=3&&op5!=4){packh((const uint8_t*)msg,cache8,packed504);memcpy(msg,packed504,504);}
 int cpu=(unsigned)now()-start;
 Frag p={.magic=TAG,.seq=id,.op=op5};int count=0;
 for(int i=0;i<(n+239)/240;i++){
  int z=n-i*240;if(z>240)z=240;
  p.part=i;memcpy(p.data,msg+240*i,z);unsigned age=(unsigned)now()-start;p.elapsed=age>65535?65535:age;
  if(!post(edge,&p,z+8))break;
  count++;
 }
 int initial_us=(unsigned)now()-start,answer=0;uint32_t crc=0;
 while((unsigned)(now()-start)<240000){
   if(req==2&&dsp_done)break;
   if(req==1&&!answer){
     p.magic=ADD;int k=0;
     for(int i=0;i<21;i++)if(requested&(1u<<i)){memcpy(p.data+k,cache8+48*i,48);k+=48;}
     crc=esp_rom_crc32_le(0,(uint8_t*)p.data,k);answer=post(edge,&p,k+8)?1:-1;
   }else ulTaskNotifyTake(pdTRUE,1);
 }
 while(!dsp_done)vTaskDelay(1);
 printf("TX %d %d %d %d %d %d %d %d %lu %d %d %d %d %lu %lu %lu %u\n",id,op5,rounds,count,cpu,initial_us,finished,finish_ok,(unsigned long)requested,answer,dsp_done,me,n,(unsigned long)esp_rom_crc32_le(0,(const uint8_t*)msg,n),(unsigned long)crc,(unsigned long)(uint32_t)dsp_sig,(unsigned)p.elapsed);
}

void app_main(void){
 ESP_ERROR_CHECK(nvs_flash_init());ESP_ERROR_CHECK(esp_netif_init());ESP_ERROR_CHECK(esp_event_loop_create_default());
 wifi_init_config_t cfg=WIFI_INIT_CONFIG_DEFAULT();cfg.nvs_enable=0;
 ESP_ERROR_CHECK(esp_wifi_init(&cfg));ESP_ERROR_CHECK(esp_wifi_set_storage(WIFI_STORAGE_RAM));
 ESP_ERROR_CHECK(esp_wifi_set_mode(WIFI_MODE_STA));ESP_ERROR_CHECK(esp_wifi_start());
 ESP_ERROR_CHECK(esp_wifi_set_ps(WIFI_PS_NONE));ESP_ERROR_CHECK(esp_wifi_set_channel(6,WIFI_SECOND_CHAN_NONE));
 ESP_ERROR_CHECK(esp_wifi_set_max_tx_power(8));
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
  ESP_ERROR_CHECK(esp_now_set_peer_rate_config(edge,&rc));ESP_ERROR_CHECK(esp_now_register_send_cb(sendcb));
  peer.channel=0;memcpy(peer.peer_addr,dst,6);
  ESP_ERROR_CHECK(esp_now_add_peer(&peer));
  ESP_ERROR_CHECK(esp_now_set_peer_rate_config(dst,&rc));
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
  if(send && ch=='C'){
   uint8_t channel=0;
   if(uart_read_bytes(0,&channel,1,100)==1 && (channel==1||channel==6||channel==11)){
    int rc=esp_wifi_set_channel(channel,WIFI_SECOND_CHAN_NONE);
    uint8_t current;wifi_second_chan_t otherch;esp_wifi_get_channel(&current,&otherch);
    esp_wifi_set_max_tx_power(24);
    printf("CH %d %d\n",current,rc);
   }
   continue;
  }
  if(!send||ch=='B'){
   if(ch=='D'){printf("MASK %d %d\n",other!=NULL,(int)esp_get_free_heap_size());continue;}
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
   if(ch=='A'){uint16_t a[2];if(uart_read_bytes(0,a,4,100)==4&&a[0]&&a[1]<=7)launch(a[0],a[1]);}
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
    uint16_t a[3];if(uart_read_bytes(0,a,6,100)!=6||a[1]>10||a[2]>12)continue;
    release_id=0;id=a[0];rounds=a[2];printf("READY %d %d\n",id,me);
    unsigned st=now();while(release_id!=id&&(unsigned)(now()-st)<1200000)esp_rom_delay_us(15);
    if(release_id==id)perform(a[1]);else puts("MISSED");
  }
 }
}




