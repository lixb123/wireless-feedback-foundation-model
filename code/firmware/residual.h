#define GD 40
typedef struct {
 uint8_t mac[20][59],best[59];
 int lo[20],hi[20],n,kind;
 uint32_t residual[20],base;
 
} List;
static List bank[2];
static inline uint32_t err59(const uint8_t *a){
 uint32_t tail;memcpy(&tail,a+55,4);
#ifdef _WIN32
 uint32_t c=0xffffffff;
 for(int i=0;i<55;i++){c^=a[i];for(int j=0;j<8;j++)c=(c>>1)^(0xedb88320u&(-(c&1)));}
 return (~c)^tail;
#else
 return esp_rom_crc32_le(0,a,55)^tail;
#endif
}
static void combine(List *z,const uint8_t *base,int depth){
 if(z->kind||depth<2)return;
 for(int i=0;i<z->n;i++)for(int j=i+1;j<z->n;j++){
  if(z->lo[i]<=z->hi[j])continue;
  if((z->base^z->residual[i]^z->residual[j])==0){
   for(int b=0;b<59;b++)z->best[b]=base[b]^z->mac[i][b]^z->mac[j][b];
   if(!err59(z->best)){z->kind=2;return;}
  }
 }
 if(depth<3)return;
 for(int i=0;i<z->n;i++)for(int j=i+1;j<z->n;j++){
  if(z->lo[i]<=z->hi[j])continue;
  uint32_t t=z->residual[i]^z->residual[j];
  for(int k=j+1;k<z->n;k++)if(z->lo[j]>z->hi[k]&&z->residual[k]==t){
   for(int b=0;b<59;b++)z->best[b]=z->mac[i][b]^z->mac[j][b]^z->mac[k][b];
   if(!err59(z->best)){z->kind=3;return;}
  }
 }
}
static inline int check_alt(const uint8_t *b,uint8_t *saved){
 uint8_t a[59]={0};int st=0;
 for(int i=0;i<7;i++)st=(st<<1)|b[i];
 for(int i=7;i<488;i++){
  int fb=((st>>6)^(st>>3))&1;st=((st<<1)&126)|fb;
  if(i>=16)a[(i-16)>>3]|=(b[i]^fb)<<(i&7);
 }
 if(saved)memcpy(saved,a,59);
 uint32_t tail;memcpy(&tail,a+55,4);
#ifdef _WIN32
 uint32_t c=0xffffffff;
 for(int i=0;i<55;i++){c^=a[i];for(int j=0;j<8;j++)c=(c>>1)^(0xedb88320u&(-(c&1)));}
 return (~c)==tail;
#else
 return esp_rom_crc32_le(0,a,55)==tail;
#endif
}
static inline int prevstateg(const int16_t *v,int d,int st,int n){int p=st>>1;return p+(v[p+n]-d>v[p]+d?n:0);}
#define NFTR 80
#define MASKS 5
typedef struct {
 int8_t q[988],rs[988],w[988];
 uint8_t best[59];
 float x[NFTR],h[21][5];uint32_t masks[MASKS];
 uint8_t rowerr[21];uint8_t firstbits[494];int coarse,events,absSum,quality;
} Frame;
static int paths(Frame *fr,const int8_t *q,const int16_t (*fw0)[64],const int8_t (*code)[2],int n,int core,int pass,int cap){
 uint8_t origbits[494],trialbits[494],base[59];int st=0,checked=0;
 for(int i=493;i>=0;i--){origbits[i]=st&1;int d=code[st][0]*q[2*i]+code[st][1]*q[2*i+1];st=prevstateg(fw0[i],d,st,n);}
 check_alt(origbits,base);
 if(pass==0)memcpy(fr->firstbits,origbits,494);
 if(pass==1){
  int sign=0,bad=0,hard=0,tot=0,absq=0,sq=0,flips=0,neg=0,exact=0,zero=0;
  for(int i=0;i<494;i++){
   flips+=origbits[i]!=fr->firstbits[i];
   sign=(sign*2+origbits[i])&(4*n-1);
   for(int k=0;k<2;k++){
    int t=2*i+k,v=code[sign][k]*q[t];tot+=v;absq+=abs(v);sq+=v*v;
    if(v<0){bad++;neg-=v;hard+=v<=-5;}
    if(!fr->q[t]){zero++;exact+=v<0;}
   }
  }
  float *xx=fr->x;xx[40]=flips;xx[41]=bad;xx[42]=neg;xx[43]=hard;
  xx[44]=tot/sqrtf(1+sq);xx[45]=(float)neg/(1+absq);
  xx[46]=(float)exact/(1+zero);xx[47]=absq/sqrtf(1+sq);
  for(int j=0;j<8;j++)xx[48+j]=absq?xx[8+j]*1000/absq:0;
 }
 List *z=bank+core;
 z->n=z->kind=0;z->base=err59(base);
 if(pass<2){
  int err=0,mismatch=0,oui=0;
  for(int i=0;i<6;i++){
   err+=__builtin_popcount((unsigned)(base[4+i]^255));
   mismatch+=__builtin_popcount((unsigned)(base[4+i]^base[16+i]));
  }
  for(int i=0;i<3;i++)oui+=__builtin_popcount((unsigned)(base[25+i]^base[34+i]));
  float *hh=fr->x+56+pass*4;
  hh[0]=err;hh[1]=mismatch;hh[2]=oui;
  // Known fields in the lab broadcast frame format. No source ID, sequence, payload or FCS.
  const uint8_t pos[]={0,4,5,6,7,8,9,16,17,18,19,20,21,24,25,26,27,32,33,34,35,36,37,38};
  const uint8_t val[]={0xd0,255,255,255,255,255,255,255,255,255,255,255,255,127,24,254,52,221,21,24,254,52,4,2};
  int errors=0,bytes=0;
  for(unsigned t=0;t<sizeof(pos);t++){
   int d=__builtin_popcount((unsigned)(base[pos[t]]^val[t]));
   errors+=d;bytes+=(d!=0);
   if(pass==1)fr->rowerr[(pos[t]+2)/3]+=d;
  }
  fr->x[64+2*pass]=errors;fr->x[65+2*pass]=bytes;
  hh[3]=__builtin_popcount((unsigned)(base[0]^0xd0));
 }
 if(!z->base){memcpy(fr->best,base,59);return 1;}
 if(pass==0)memcpy(fr->best,base,59);
 st=0;
 float *xx=fr->x;int offset=pass?16:8;
 for(int i=493;i>=0;i--){
  int orig=st;int d=code[st][0]*q[2*i]+code[st][1]*q[2*i+1],p=st>>1;
  int diff=fw0[i][p]-fw0[i][p+n]+2*d;
  int a=p+(diff<0?n:0),b=a^n;
  int delta=abs(diff)/2;
  st=a;
  if(pass<2){
   if(delta<8)xx[offset+delta]++;
   if(delta<=3){if(pass)fr->events++;else fr->coarse++;}
   if(pass&&delta<=12){
    float *h=fr->h[i/24];
    h[0]+=13-delta;h[1]+=delta<=3;
    if(delta<=3)xx[24+i/96]++;
   }
  }
  if(delta>cap)continue;
  if(checked>=20){if(pass==2)break;else continue;}
  int probe=checked<20;
  int seedchange=0,begin=i;
  if(probe)memcpy(trialbits,base,59);
  int num=0;
  for(int t=i;t>=0;t--){
   int u,v;
   if(t==i){u=(a>=n?2*n:0)+orig;v=u^(2*n);}
   else{
    if(probe&&((b^a)&1)){
      if(t<7){
        if(!seedchange){
         uint8_t xorbuf[59];for(int j=0;j<59;j++)xorbuf[j]=trialbits[j]^base[j];
         memcpy(trialbits,origbits,494);
         for(int j=16;j<488;j++)trialbits[j]^=(xorbuf[(j-16)>>3]>>(j&7))&1;
         seedchange=1;
        }
        trialbits[t]^=1;
      }else if(t>=16&&t<488)trialbits[(t-16)>>3]^=1u<<(t&7);
    }
    int aa=prevstateg(fw0[t],code[a][0]*q[2*t]+code[a][1]*q[2*t+1],a,n);
    int bb=prevstateg(fw0[t],code[b][0]*q[2*t]+code[b][1]*q[2*t+1],b,n);
    u=a+(aa>=n?2*n:0);v=b+(bb>=n?2*n:0);a=aa;b=bb;
   }
   if(pass==1)for(int j=0;j<2;j++)if(code[u][j]!=code[v][j]){
    int l=2*t+j;int r=-fr->rs[l]*code[u][j];
    fr->h[t/24][2]+=4-delta;
    fr->h[t/24][3]+=r*(4-delta);
    num++;
   }
   begin=t;if(a==b)break;
  }
  int valid=0;
  if(probe){
   uint8_t *cand=z->mac[checked];
   if(seedchange)check_alt(trialbits,cand);else memcpy(cand,trialbits,59);
   z->n++;z->lo[checked]=begin;z->hi[checked]=i;
   z->residual[checked]=err59(cand);
   valid=z->residual[checked]==0;
   if(valid&&!z->kind){z->kind=1;memcpy(z->best,cand,59);}
  }
  if(pass==1){
   xx[30]+=num;if(num>xx[31])xx[31]=num;xx[32]+=i-begin;
  }
  checked++;
 }
 combine(z,base,3);
 if(z->kind){memcpy(fr->best,z->best,59);return 1+z->kind;}
 return 0;
}
static void initframe(Frame *z,const uint8_t *buf){
 memset(z,0,sizeof(*z));uint8_t c[504];
 unpackh(buf,c,z->rs);
 for(int i=0;i<988;i++){
  int q=unpackq(c,i);
  z->q[i]=q;z->w[i]=q*3+z->rs[i];z->x[abs(q)]++;
  z->absSum+=abs(q);z->h[i/48][4]+=abs(q);
  z->x[33]+=z->rs[i]!=0;
  z->x[34]+=q*q;
 }
}
static void masks4(Frame *z){
 for(int m=0;m<MASKS;m++){
  int a=0;float score[21];float best=0;
  for(int i=0;i<21;i++){
   float *h=z->h[i];float factor=i==20?48.f/28:1;
   float v=m==0?h[2]*3+h[0]:m==1?h[0]:m==2?h[2]-h[3]*2:m==3?-h[4]*factor:h[0]+h[1]*16+h[3]*3;
   score[i]=v;
   if(h[m]>best)best=h[m];
  }
  z->x[35+m]=best;
  for(int i=0;i<4;i++){
   int j=0;for(int k=1;k<21;k++)if(score[k]>score[j])j=k;
   a|=1<<j;score[j]=-1e9f;
  }
  z->masks[m]=a;
  if(!m){
   float *x=z->x;
   for(int j=0;j<21;j++){
    float *u=z->h[j];int hit=(a>>j)&1;
    x[68+hit]+=z->rowerr[j]!=0;x[70+hit]+=z->rowerr[j];
    x[72+hit]+=u[0];x[74+hit]+=u[1];x[76+hit]+=u[2];x[78+hit]+=u[3];
   }
  }
 }
}
static void merge4(Frame *z,uint32_t mask,const int8_t *f,int gain){
 int p=0;
 for(int j=0;j<21;j++){
  for(int k=0;k<48&&48*j+k<988;k++){
   int i=48*j+k,v=gain*z->q[i]+z->rs[i];
   if((mask>>j)&1){
    int a=f[p+3*(k%16)+k/16]*gain*7;
    v=(a+(a>=0?63:-63))/127;
   }
   z->w[i]=v;
  }
  if((mask>>j)&1)p+=48;
 }
}
