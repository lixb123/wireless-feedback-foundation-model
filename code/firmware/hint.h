#include <stdint.h>
#include <string.h>
#include <stdlib.h>
#include <math.h>
#define LENGTH 988
#define TYPES 12
#define DIM 20
static inline int codepos(int i){int k=i%48;return (i/48)*48+3*(k%16)+k/16;}
static inline int unpackq(const uint8_t *buf,int i){
 int j=codepos(i);int x=(buf[j/2]>>((j%2)*4))&15;return x>=8?x-16:x;
}
static inline void putbit(uint8_t *s,int j,int b){if(b)s[j>>3]|=1<<(j&7);}
static inline int bitof(const uint8_t *s,int j){return (s[j>>3]>>(j&7))&1;}
static inline void setq(uint8_t *s,int i,int v){int j=codepos(i);s[j/2]|=(v&15)<<((j%2)*4);}
#ifdef _WIN32
__declspec(dllexport)
#endif
int packh(const uint8_t *coarse,const int8_t *fine,uint8_t *wire){
 int len=1;
 for(int i=0;i<LENGTH;i++){
  int d=abs(unpackq(coarse,i));len+=2+d-(d==7);
 }
 int rice=len<=4032,p=1;
 memset(wire,0,504);wire[0]=rice;
 for(int i=0;i<LENGTH;i++){
  int v=unpackq(coarse,i),d=abs(v);
  int s=d?v<0:fine[codepos(i)]<0;
  putbit(wire,p++,s);
  if(rice){for(int k=0;k<d;k++)putbit(wire,p++,1);if(d<7)p++;}
  else{for(int k=0;k<3;k++)putbit(wire,p++,(d>>k)&1);}
 }
 for(int d=1;d<=7&&p<4032;d++)for(int i=0;i<LENGTH&&p<4032;i++){
  int v=unpackq(coarse,i);if(abs(v)==d)putbit(wire,p++,7*fine[codepos(i)]<127*v);
 }
 return rice;
}
#ifdef _WIN32
__declspec(dllexport)
#endif
int unpackh(const uint8_t *wire,uint8_t *coarse,int8_t *resid){
 int rice=wire[0]&1,p=1,n=0;
 memset(coarse,0,504);memset(resid,0,LENGTH);
 for(int i=0;i<LENGTH;i++){
  if(p>=4032)return -1;
  int s=bitof(wire,p++),d=0;
  if(rice){while(d<7&&p<4032&&bitof(wire,p++))d++;}
  else{for(int k=0;k<3;k++)d|=bitof(wire,p++)<<k;}
  setq(coarse,i,s?-d:d);
  if(!d){resid[i]=s?-1:1;n++;}
 }
 for(int d=1;d<=7&&p<4032;d++)for(int i=0;i<LENGTH&&p<4032;i++)
  if(abs(unpackq(coarse,i))==d){resid[i]=bitof(wire,p++)?-1:1;n++;}
 return n;
}
#ifdef _WIN32
__declspec(dllexport)
#endif
void propose_h(const int8_t *sg,const uint8_t *gap,const float *amb,const int8_t *resid,uint32_t *sets,float out[TYPES][DIM]){
 float h[21][8]={{0}};
 for(int i=0;i<988;i++){
  int d=gap[i],r=-sg[i]*resid[i];float *v=h[i/48];
  if(d==0){v[0]++;v[1]+=r;}
  if(d<=2){v[2]++;v[3]+=r;}
  if(d<=4){v[4]++;v[5]+=r;}
  if(d<=8){v[6]++;v[7]+=r;}
 }
 for(int m=0;m<TYPES;m++){
  float u[21];
  for(int j=0;j<21;j++){
   float *v=h[j];float a=amb[j];
   switch(m){
    case 0:break;
    case 1:a+=2*v[1];break;
    case 2:a+=5*v[1];break;
    case 3:a+=20*v[1];break;
    case 4:a+=2*v[3];break;
    case 5:a+=5*v[3];break;
    case 6:a+=20*v[3];break;
    case 7:a+=3*v[5];break;
    case 8:a+=3*v[7];break;
    case 9:a+=3*v[1]+1.5f*v[3]+.5f*v[5];break;
    case 10:a=8*v[1]+3*v[3]-amb[j];break;
    default:a=v[1]*15+v[3]*5+v[5]*2+amb[j];
   }
   u[j]=a;
  }
  uint32_t mask=0;
  for(int l=0;l<4;l++){
   int k=0;for(int j=1;j<21;j++)if(u[j]>u[k])k=j;
   mask|=1u<<k;u[k]=-1.e9f;
  }
  sets[m]=mask;float *x=out[m];memset(x,0,DIM*sizeof(float));
  for(int j=0;j<21;j++){
   int off=(mask&(1u<<j))?0:10;
   for(int t=0;t<8;t++)x[off+t]+=h[j][t];
   x[off+8]+=amb[j];if(amb[j]>x[off+9])x[off+9]=amb[j];
  }
 }
}
