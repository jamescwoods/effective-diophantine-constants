// Discovery heuristic only. Enumerate primitive positive-real-root polynomials with p-adically
// constrained coefficients near the active physical maxima of the linear program.
#include <array>
#include <cmath>
#include <vector>
#include <algorithm>
#include <numeric>
#include <cstdio>
#include <cstdint>
#include <set>
#include <iostream>
using namespace std;
using Z=long long; using F=long double; using Poly=array<Z,5>;
int s,ng,cap,degmax; F X[70],W[70],lambda[7],dc,mu,neg,lo,hi; int primes[7],rs[7];
Z evalval(Z a,int p){if(!a)return 300; int v=0;while(a%p==0){v++;a/=p;}return v;}
F value(const Poly &a,F x){F y=0;for(int j=4;j>=0;j--)y=y*x+a[j];return y;}
int degree(const Poly&p){for(int k=4;k>=0;k--)if(p[k])return k;return 0;}
set<pair<double,Poly>> best; set<Poly> list; int tested=0,valid=0;
void price(Poly a,array<F,4> z,int d) {
 if(a[0]==0||a[d]<=0)return;
 Z g=0;for(auto v:a)g=gcd(g,llabs(v));if(g!=1)return;
 int n=d+1;
 for(int j=0;j<n;j++){
  F x=j==0?lo:(j==d?hi:(z[j]+z[j-1])/2),f=value(a,x);
  if((d-j)%2)f=-f;
  if(f<=1e-10L)return;
 }
 if(list.size()>900000)list.clear();
 if(!list.insert(a).second)return; valid++;
 F score=d*dc+logl(fabsl(value(a,-neg)))/mu;
 for(int j=0;j<s;j++){Z v=250;for(int i=0;i<=d;i++)v=min(v,evalval(a[i],primes[j])+i*rs[j]);score-=v*lambda[j];}
 for(int j=0;j<ng;j++)score+=W[j]*logl(max(1e-20L,fabsl(value(a,X[j]))));
 if(score>=-1e-7L)return;
 best.emplace(double(score),a);if(best.size()>60)best.erase(prev(best.end()));
}
void trydiv(int d, const array<F,4>&z,const array<Z,4>&mods){
 int perm[4]={0,1,2,3};
 int itin=0;
 do {
 // Match highest coefficient to all target roots, then reinterpolate successively on one fewer root.
 for(int A=1;A<=cap;A++) {
  Poly a{};a[d]=A;
  for(int k=d-1;k>=0;k--){
   F val=0;
   for(int l=0;l<=k;l++){F zz=z[perm[l]], b=0; for(int j=d;j>k;j--) b=b*zz+a[j];
    F num=-b*powl(zz,k+1);for(int j=0;j<=k;j++)if(l!=j)num/=(zz-z[perm[j]]);val+=num;}
   a[k]=llround(val/mods[k])*mods[k];
  }
  tested++;price(a,z,d);
 }
 itin++;
 }while(next_permutation(perm,perm+d)&&itin<6);
}
void copes(int d,array<F,4>z,int j,array<Z,4>v) {
 if(j==s){trydiv(d,z,v);return;}
 int p=primes[j],mx=min(d*rs[j],int(logl(1.1L*cap*powl(hi,d)/v[0])/logl(p)+1e-9L));
 for(int c=0;c<=mx;c++){array<Z,4>w=v;for(int k=0;k<d;k++)for(int l=k*rs[j];l<c;l++)w[k]*=p;copes(d,z,j+1,w);}
}
void choose(int d,int i,int j,array<F,4>z,const vector<F>& pts) {
 if(i==d){copes(d,z,0,{1,1,1,1});return;}
 for(;j+(d-i)<=int(pts.size());j++){z[i]=pts[j];choose(d,i+1,j+1,z,pts);}
}
int main(int argc,char**argv){
 if(argc<3)return 2;cap=atoi(argv[1]);degmax=atoi(argv[2]);cin>>s>>ng>>lo>>hi>>neg>>mu>>dc;
 for(int j=0;j<s;j++)cin>>primes[j]>>rs[j]>>lambda[j];
 vector<F>pts;
 for(int j=0;j<ng;j++){cin>>X[j]>>W[j];if(pts.empty()||X[j]-pts.back()>.12L)pts.push_back(X[j]);}
 for(int d=1;d<=degmax;d++)choose(d,0,0,{},pts);
 cout<<tested<<" "<<valid<<"\n";
 for(auto const& [v,p]:best){cout<<v;for(int i=0;i<=degree(p);i++)cout<<" "<<p[i];cout<<"\n";}
}
