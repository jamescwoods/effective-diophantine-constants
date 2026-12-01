// Directed upper bounds for prime clearance per interval of N=Bn.
// Input: B lcm_numerator lcm_denominator lcm_offset max_endpoint_prime
//        exception_count exception_multiplier (2 or 3 exceptional factors)
//        analytic_onset interval_count ; then fractions: low high in units p/N.
// All interval endpoints are excluded when bounding the deletion downwards.
#include <iostream>
#include <fstream>
#include <vector>
#include <array>
#include <algorithm>
#include <cstdint>
#include <cmath>
#include <stdexcept>
using Z=int64_t; using W=__int128_t;
constexpr Z unit=1LL<<27, cap=1LL<<30, data_step=18;
Z up(W a,W b){return (Z)((a+b-1)/b);}
int bits(Z x){return 64-__builtin_clzll(x);}
Z sqceil(Z x){Z s=std::sqrt((double)x);while(W(s)*s<x)++s;while(s&&W(s-1)*(s-1)>=x)--s;return s;}
struct Row{Z l,h;}; std::vector<Row> tab;
std::vector<std::pair<Z,Z>> powers;
Z indexof(Z x){if(x<1LL<<data_step)return x;int e=bits(x)-1;return ((e-data_step+1LL)<<data_step)+((x-(1LL<<e))>>(e-data_step));}
std::vector<Z> mant(8193);
void init(){
 // Directed integer atanh log. Error < 3000*2^-56 + 2*(1/3)^37/(37*(1-1/9)) < 2^-27.
 constexpr Z Q=1LL<<56;
 for(Z k=0;k<=8192;k++){
   Z t=W(k)*Q/(16384+k),t2=W(t)*t/Q,term=t,sm=0;
   for(Z j=1;j<37;j+=2){sm+=term/j;term=W(term)*t2/Q;}
   mant[k]=(2*sm)>>(56-27);
 }
 const int block=1<<19; std::vector<int> primes;
 for(int x=2;x*x<=cap;x++){bool ok=true;for(int p:primes){if(p*p>x)break;if(x%p==0){ok=false;break;}}if(ok)primes.push_back(x);}
 Z low=0,high=0;
 for(int a=0;a<cap;a+=block){
  std::vector<bool> live(block,true);if(a==0){live[0]=false;live[1]=false;}
  for(int p:primes)for(int x=std::max(p*p,(a+p-1)/p*p);x<a+block;x+=p)live[x-a]=false;
  for(int j=0;j<block;j++){Z x=a+j;
   if(live[j]){
    int e=bits(x)-1; Z idx=((x<<13)>>e)-8192;
    Z den=(8192+idx)<<e,rem=(x<<13)-den,lin=W(rem)*unit/den;
    Z lo=e*mant[8192]+mant[idx]+lin-lin/16384-2;
    Z hi=e*(mant[8192]+2)+mant[idx]+lin+3;
    low+=lo;high+=hi;
    if(x*x<=cap)for(Z pp=x*x;pp<=cap;pp*=x)powers.emplace_back(pp,hi);
   }
   if(Z(tab.size())==indexof(x))tab.push_back({low,high});
  }
 }
 tab.push_back({low,high});std::sort(powers.begin(),powers.end());Z sm=0;
 for(auto& v:powers){sm+=v.second;v.second=sm;}
}
W theta(Z x,bool upper){
 if(x<cap){auto i=indexof(x);return upper?tab[i+1].h:tab[i].l;}
 if(upper)return (W(x)*unit*(50000000+1)+50000000-1)/50000000;
 return W(x)*unit*(50000000-1)/50000000-W(237)*unit*sqceil(x)/100-2;
}
W psi(Z x){
 if(x<cap){
  auto i=std::upper_bound(powers.begin(),powers.end(),std::pair<Z,Z>{x,INT64_MAX});
  return theta(x,true)+(i==powers.begin()?0:(--i)->second);
 }
 return (W(x)*unit*(50000001)+49999999)/50000000+W(94)*unit*sqceil(x)/100+2;
}
int main(int ac,char**av){if(ac<2)return 2;init();
 for(int f=1;f<ac;f++){
 std::ofstream samples(std::string(av[f])+".samples");std::ifstream fp(av[f]);Z B,ln,ld,adj,bad,exn,exm,top,num;
 fp>>B>>ln>>ld>>adj>>bad>>exn>>exm>>top>>num; if(!fp||top>(1LL<<46))throw std::runtime_error("parameters");
 std::vector<std::array<Z,4>> intervals(num);
 for(auto& v:intervals)for(auto& t:v)fp>>t;
 Z ns;fp>>ns;std::vector<Z>slope(ns),loss(ns,0);for(auto&t:slope)fp>>t;
 const std::array<Z,6> cuts={1LL<<20,1LL<<21,1LL<<22,1LL<<23,1LL<<24,1LL<<25};std::array<Z,6> worst{};Z ct=0;
 for(Z lo=B;lo<top;){
  // Certify all multiples B inside [lo,hi], evaluating lower and upper ends outward.
  Z hi=std::min(top,lo+std::max(B,lo/(num?12000:100000))); hi=std::min(top,hi/B*B); if(hi<=lo)hi=top;
  W cost=psi(Z(W(ln)*hi/ld)+adj); W sample=psi(Z(W(ln)*lo/ld)+adj);
  for(auto v:intervals){Z x=Z(W(hi)*v[0]/v[1]);x=std::max(x,bad);
   Z y=Z((W(lo)*v[2]-1)/v[3]);Z xs=std::max(bad,Z(W(lo)*v[0]/v[1]));
   if(xs<y){W sub=theta(y,false)-theta(xs,true);if(sub>0)sample-=sub;}
   if(x<y){W sub=theta(y,false)-theta(x,true);if(sub>0)cost-=sub;}
  }
  cost+=W(exn)*bits(exm*hi+3)*(mant[8192]+2);
  sample+=W(exn)*bits(exm*lo+3)*(mant[8192]+2); samples<<lo<<" "<<up(sample,unit)<<"\n";
  for(size_t j=0;j<slope.size();j++){
   W z=cost*100000000-W(slope[j])*lo*unit;
   if(z>0)loss[j]=std::max(loss[j],up(z,W(100000000)*unit));
  }
  for(size_t j=0;j<cuts.size();j++)if(hi>=cuts[j])worst[j]=std::max(worst[j],up(cost*100000000,W(lo)*unit));
  lo=hi;++ct;
 }
 std::cout<<av[f]<<" intervals "<<ct<<'\n';for(size_t j=0;j<slope.size();j++)std::cout<<"affine "<<slope[j]<<' '<<loss[j]<<'\n';
 for(size_t j=0;j<cuts.size();j++)std::cout<<"tail "<<cuts[j]<<' '<<worst[j]<<'\n';
 }
}
