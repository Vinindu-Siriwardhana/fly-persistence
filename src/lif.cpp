// LIF whole-brain simulator matching the Brian2 semantics of philshiu/Drosophila_brain_model (model.py).
// Per step: exact linear update (skipped while refractory) -> threshold -> delayed synapses and Poisson input
// (synapses ignored by refractory targets) -> reset. dt 0.1 ms.
// usage: lif NET.bin INPUT.txt OUT.bin THREADS SEED WSYN_mV
// extra lines: "O step" (Poisson input off from step) | "W neuron scale" (scale outputs) | "K neuron" (drop connections among K neurons)
// "D U tau_ms" (synaptic depression, all neurons) | "E neuron U tau_ms" (depression, one neuron): each spike is scaled by x, then x*=(1-U); x recovers to 1 with tau
// INPUT.txt: "trials T steps S" then lines "P neuron rateHz" | "S neuron" (silence outputs) | "F trial step neuron" (forced spike)
#include <cstdio>
#include <cstdlib>
#include <cstdint>
#include <cmath>
#include <vector>
#include <random>
#include <omp.h>
using namespace std;
int main(int c,char**a){
  if(c<7){fprintf(stderr,"bad args\n");return 2;}
  FILE*f=fopen(a[1],"rb"); if(!f)return 3; int64_t N,M;
  if(fread(&N,8,1,f)!=1||fread(&M,8,1,f)!=1)return 3;
  vector<int64_t>ptr(N+1); vector<int32_t>post(M); vector<float>w(M);
  if(fread(ptr.data(),8,N+1,f)!=size_t(N+1)||fread(post.data(),4,M,f)!=size_t(M)||fread(w.data(),4,M,f)!=size_t(M))return 3;
  fclose(f);
  const double ws=atof(a[6]); int T=0,S=0; f=fopen(a[2],"r"); if(!f||fscanf(f," trials %d steps %d",&T,&S)!=2)return 4;
  vector<pair<int,double>>poi; vector<char>sil(N,0),forced(N,0); int off=1<<30; vector<float>sc(N,1.f); vector<char>kk_(N,0); vector<float>dU(N,0.f),dT(N,1.f); bool dep=false; struct Ev{int s,n;}; vector<vector<Ev>>ev(T);
  char k; while(fscanf(f," %c",&k)==1){int x,y,z;double r,r2;
    if(k=='P'&&fscanf(f,"%d %lf",&x,&r)==2)poi.push_back({x,r}); else if(k=='S'&&fscanf(f,"%d",&x)==1)sil[x]=1;
    else if(k=='O'&&fscanf(f,"%d",&x)==1)off=x; else if(k=='W'&&fscanf(f,"%d %lf",&x,&r)==2)sc[x]=r; else if(k=='K'&&fscanf(f,"%d",&x)==1)kk_[x]=1;
    else if(k=='D'&&fscanf(f,"%lf %lf",&r,&r2)==2){dep=true;for(int64_t i=0;i<N;i++){dU[i]=r;dT[i]=r2;}} else if(k=='E'&&fscanf(f,"%d %lf %lf",&x,&r,&r2)==3){dep=true;dU[x]=r;dT[x]=r2;}
    else if(k=='F'&&fscanf(f,"%d %d %d",&x,&y,&z)==3){ev[x].push_back({y,z});forced[z]=1;} else return 5;}
  fclose(f);
  for(int64_t i=0;i<N;i++)for(int64_t j=ptr[i];j<ptr[i+1];j++){w[j]*=sc[i]; if(kk_[i]&&kk_[post[j]])w[j]=0;}
  const double dt=.1,tm=20,ts=5,em=exp(-dt/tm),eg=exp(-dt/ts),kk=(1/tm)/(1/tm-1/ts)*(eg-em),vth=7,pw=ws*250; const int D=18,R=22;
  vector<vector<int32_t>>out(T);
  #pragma omp parallel for schedule(dynamic,1) num_threads(atoi(a[4]))
  for(int t=0;t<T;t++){
    mt19937_64 g64(uint64_t(atoll(a[5]))*1000003u+t); uniform_real_distribution<double>U(0,1);
    vector<double>v(N,0),g(N,0); vector<int32_t>rf(N,R); vector<uint8_t>ref(N,0); vector<vector<int32_t>>rr(R); for(auto&p:poi)rf[p.first]=0;
    vector<vector<int32_t>>ring(D+1); size_t e=0; vector<int32_t>act; bool dense=false; vector<char>on(N,0); auto wake=[&](int i){if(!on[i]){on[i]=1;act.push_back(i);}}; for(auto&p:poi)wake(p.first); for(int64_t i=0;i<N;i++)if(forced[i])wake(i);
    vector<int32_t>sp; vector<double>X(dep?N:0,1.),A(dep?N:0,1.); vector<int32_t>L(dep?N:0,-1);
    for(int s=0;s<S;s++){
      double*V=v.data(),*G=g.data(); sp.clear(); if(s>=R)for(int i:rr[s%R])ref[i]=0;
      // only neurons that ever received input can differ from rest; the rest stay exactly at 0
      // once many neurons are awake, sweep all of them in memory order (same arithmetic, far fewer cache misses)
      if(!dense&&act.size()>size_t(N/8))dense=true;
      // refractory neurons sit at exactly 0 and their synaptic input is masked, so the sweep needs no refractory test
      if(dense){const int CH=1024;
        for(int64_t b=0;b<N;b+=CH){const int64_t e2=b+CH<N?b+CH:N; double mx=0;
          #pragma omp simd reduction(max:mx)
          for(int64_t i=b;i<e2;i++){const double v1=V[i]*em+G[i]*kk; G[i]*=eg; V[i]=v1; mx=v1>mx?v1:mx;}
          if(mx>vth)for(int64_t i=b;i<e2;i++)if(V[i]>vth&&!forced[i])sp.push_back(int32_t(i));}
      } else for(size_t h=0;h<act.size();h++){int i=act[h]; {V[i]=V[i]*em+G[i]*kk;G[i]*=eg; if(V[i]>vth&&!forced[i])sp.push_back(i);}}
      for(;e<ev[t].size()&&ev[t][e].s==s;e++)sp.push_back(ev[t][e].n);
      for(int i:sp){if(dep){double x=L[i]<0?1.:1-(1-X[i])*exp(-(s-L[i])*dt/dT[i]);A[i]=x;X[i]=x*(1-dU[i]);L[i]=s;}if(rf[i])ref[i]=1;out[t].push_back(s);out[t].push_back(i);}
      ring[s%(D+1)]=sp; rr[s%R].clear(); for(int i:sp)if(rf[i])rr[s%R].push_back(i);
      if(s>=D)for(int i:ring[(s-D)%(D+1)])if(!sil[i]){const double ax=dep?A[i]:1;if(dense){const double f=ws; if(dep){for(int64_t j=ptr[i];j<ptr[i+1];j++){if(!ref[post[j]])G[post[j]]+=w[j]*f*ax;}} else {for(int64_t j=ptr[i];j<ptr[i+1];j++){if(!ref[post[j]])G[post[j]]+=w[j]*f;}}} else for(int64_t j=ptr[i];j<ptr[i+1];j++)if(!ref[post[j]]){G[post[j]]+=dep?w[j]*ws*ax:w[j]*ws;wake(post[j]);}}
      if(s<off)for(auto&p:poi)if(U(g64)<p.second*dt*1e-3)V[p.first]+=pw;
      for(int i:sp){V[i]=0;G[i]=0;}
    }}
  f=fopen(a[3],"wb"); for(int t=0;t<T;t++)for(size_t i=0;i<out[t].size();i+=2){int32_t r[3]={t,out[t][i],out[t][i+1]};fwrite(r,4,3,f);} fclose(f);
}
