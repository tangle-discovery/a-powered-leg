// Small networks with hand-written gradients. Float, batched; act(x) = x(27+x^2)/(27+9x^2), a tanh made of + and * only, so that src/net.js gives the same value everywhere.
#pragma once
#include <vector>
#include <cmath>
#include <cstdio>
#include <cstring>
#include <algorithm>
#include <random>
using std::vector;
#pragma GCC push_options
#pragma GCC optimize("Ofast")
struct MLP { vector<int> s; vector<int> off; int n=0;
  void init(vector<int> z){ s=z; off.clear(); n=0; for(size_t i=0;i+1<s.size();i++){ off.push_back(n); n+=(s[i]+1)*s[i+1]; } } };
static inline void actv(float*x,int n){ for(int i=0;i<n;i++){ float y=std::min(3.f,std::max(-3.f,x[i])),q=y*y; x[i]=y*(27+q)/(27+9*q); } }
struct Work { vector<vector<float>> a, z; };           // a[l]: output of layer l (a[0] input), z[l]: before act
static void fwd(const MLP&m,const float*w,const float*x,int B,Work&k){ int L=m.s.size()-1; k.a.resize(L+1); k.z.resize(L+1); k.a[0].assign(x,x+B*m.s[0]);
  for(int l=0;l<L;l++){ int I=m.s[l],O=m.s[l+1]; const float*W=w+m.off[l],*b=W+I*O; k.a[l+1].resize(B*O); float*o=k.a[l+1].data(); const float*in=k.a[l].data();
    for(int r=0;r<B;r++){ float*y=o+r*O; memcpy(y,b,O*4); const float*xi=in+r*I; int i=0; for(;i+7<I;i+=8){ float c0=xi[i],c1=xi[i+1],c2=xi[i+2],c3=xi[i+3],c4=xi[i+4],c5=xi[i+5],c6=xi[i+6],c7=xi[i+7]; const float*Y=W+i*O; float*__restrict yy=y; for(int j=0;j<O;j++) yy[j]+=c0*Y[j]+c1*Y[O+j]+c2*Y[2*O+j]+c3*Y[3*O+j]+c4*Y[4*O+j]+c5*Y[5*O+j]+c6*Y[6*O+j]+c7*Y[7*O+j]; } for(;i<I;i++){ float c=xi[i]; const float*w0=W+i*O; for(int j=0;j<O;j++) y[j]+=c*w0[j]; } }
    if(l+1<L){ k.z[l+1]=k.a[l+1]; actv(o,B*O); } } }
static void bwd(const MLP&m,const float*w,Work&k,vector<float>&d,int B,float*g){ int L=m.s.size()-1; vector<float> e;
  for(int l=L-1;l>=0;l--){ int I=m.s[l],O=m.s[l+1]; const float*W=w+m.off[l]; float*G=g+m.off[l],*gb=G+I*O; const float*in=k.a[l].data();
    if(l+1<L){ const float*z=k.z[l+1].data(); for(int i=0;i<B*O;i++){ float x=z[i]; float q=x*x,t=(q-9)/(27+9*q); d[i]*= q>=9?0.f:9*t*t; } }
    int r=0; for(;r+7<B;r+=8){ const float*Y=&d[r*O],*X=in+r*I; for(int j=0;j<O;j++) gb[j]+=Y[j]+Y[O+j]+Y[2*O+j]+Y[3*O+j]+Y[4*O+j]+Y[5*O+j]+Y[6*O+j]+Y[7*O+j]; for(int i=0;i<I;i++){ float c0=X[i],c1=X[I+i],c2=X[2*I+i],c3=X[3*I+i],c4=X[4*I+i],c5=X[5*I+i],c6=X[6*I+i],c7=X[7*I+i]; float*__restrict gi=G+i*O; for(int j=0;j<O;j++) gi[j]+=c0*Y[j]+c1*Y[O+j]+c2*Y[2*O+j]+c3*Y[3*O+j]+c4*Y[4*O+j]+c5*Y[5*O+j]+c6*Y[6*O+j]+c7*Y[7*O+j]; } }
    for(;r<B;r++){ const float*y=&d[r*O]; for(int j=0;j<O;j++) gb[j]+=y[j]; const float*xi=in+r*I; for(int i=0;i<I;i++){ float c=xi[i]; float*gi=G+i*O; for(int j=0;j<O;j++) gi[j]+=c*y[j]; } }
    if(l){ e.assign(B*I,0); for(int r=0;r<B;r++){ const float*y=&d[r*O]; float*er=&e[r*I]; for(int i=0;i<I;i++){ const float*wi=W+i*O; float t=0; for(int j=0;j<O;j++) t+=wi[j]*y[j]; er[i]=t; } } d.swap(e); } } }
struct Adam { vector<float> m,v; int t=0; void step(vector<float>&w,const vector<float>&g,float lr){ if(m.size()!=w.size()){ m.assign(w.size(),0); v.assign(w.size(),0); } t++; float a=1-std::pow(.9f,t),b=1-std::pow(.999f,t); for(size_t i=0;i<w.size();i++){ m[i]=.9f*m[i]+.1f*g[i]; v[i]=.999f*v[i]+.001f*g[i]*g[i]; w[i]-=lr*(m[i]/a)/(std::sqrt(v[i]/b)+1e-5f); } } };
static void initW(const MLP&m,vector<float>&w,float last,std::mt19937&r){ w.assign(m.n,0); std::normal_distribution<float> N; int L=m.s.size()-1; for(int l=0;l<L;l++){ int I=m.s[l],O=m.s[l+1]; float sc=(l==L-1?last:1.2f)/std::sqrt((float)I); for(int i=0;i<I*O;i++) w[m.off[l]+i]=sc*N(r); } }
#pragma GCC pop_options
