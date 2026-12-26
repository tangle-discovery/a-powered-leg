// the same scenes as parity.mjs, on the C made from src/core.js; prints the bits of every tenth state
#include "../build/core.h"
#include <cstdio>
#include <cstdint>
static uint32_t s=12345; static double rnd(){ s=s*1664525u+1013904223u; return s/4294967296.0; }
static void show(){ uint64_t h=1469598103934665603ull; for(int i=0;i<ND;i++){ uint64_t b; memcpy(&b,&q[i],8); h=(h^b)*1099511628211ull; memcpy(&b,&v[i],8); h=(h^b)*1099511628211ull; } printf("%016lx\n",(unsigned long)h); }
int main(){ initConst(); double P[2][NP]; FILE*f=fopen("build/base.txt","r"); for(int w=0;w<2;w++) for(int i=0;i<NP;i++) if(fscanf(f,"%lf",&P[w][i])!=1) return 1;
  for(int c=0;c<6;c++){ for(int i=0;i<NP;i++) p[i]=P[c>0?1:0][i]; if(c==1||c==3){ p[P_HEELX]=.06; p[P_HEELK]=108700; p[P_HEELK2]=2803000; p[P_BALLX]=.129; p[P_BALLK]=465000; p[P_HEELD]=.75; p[P_HEELZ]=.0029; p[P_BALLZ]=.0004; p[P_TOEX]=.174; p[P_TOEZ]=.0117; p[P_TOEK]=137000; p[P_SOFT]=480; p[P_SOFTC]=5; } if(c==2) p[M_APLAY]=.03,p[M_AHALT]=1,p[M_KHALT]=1; if(c==3){ p[M_KFRIC]=4; p[M_KSENS]=.1; p[P_TWARN]=30; p[P_TMAX]=60; } if(c==4) p[M_KPLAY]=.01, p[M_KTSENS]=0, p[M_APULL]=1500; setup(); u[MODE]=0; u[STN]=0; if(c==5){ u[STN]=5; u[STX0]=1; u[STRUN]=.28; u[STRISE]=.178; } begin(.12+.1*c); if(c==5) u[POWER]=0;
    for(int k=0;k<150;k++){ hear(); for(int i=0;i<NA;i++) ACT[i]=.6*(rnd()-.5)+.2*OB[i]; for(int i=0;i<NAD;i++) ACTD[i]=.6*(rnd()-.5)+.1*OD[i]; if(k%30==20) ACTD[3]=2; act(); if(k==10) push(150,.2,1.1); if(k==5){ u[TRIPL]=1; u[TRIPAT]=.3; u[TRIPH]=.075; } if(k==30) addBox(q[0]+.5,.04,.09,-1); for(int j=0;j<20;j++) tick(); if(k%10==0) show(); } } return 0; }
