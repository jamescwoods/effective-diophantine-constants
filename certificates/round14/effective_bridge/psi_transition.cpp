// Exact integer upper bound on log lcm for x >= 32,000,000.
#include <cstdint>
#include <fstream>
#include <iostream>
#include <vector>
#include <algorithm>
#include <stdexcept>
#include <cmath>
using I=int64_t;
int main(int argc,char**argv){
 if(argc!=2)return 2;
 constexpr I Q=I(1)<<27, N=I(1)<<30, BS=I(1)<<18, B=I(1)<<13, start=16000000;
 std::ifstream in(argv[1]);std::vector<I> lut(B);I l2;in>>l2;for(auto&y:lut)in>>y;if(!in)return 3;
 std::vector<int> ps;
 for(int p=2;I(p)*p<=N;p++){bool ok=true;for(int k:ps){if(k*k>p)break;if(p%k==0){ok=false;break;}}if(ok)ps.push_back(p);}
 std::vector<std::pair<I,int>> powers;
 for(int p:ps)for(I v=I(p)*p;v<=N;v*=p)powers.emplace_back(v,p);
 sort(powers.begin(),powers.end());size_t ptr=0;I sum=0;
 auto logup=[&](int x){
   int h=31-__builtin_clz((unsigned)x);I M=I(x)*B;
   I k=M>>h,den=k<<h,rem=M-den;
   // log(1+rem/den) <= rem/den, using 128-bit numerator.
   return h*l2+lut[k-B]+I(((__int128)rem*Q+den-1)/den);
 };
 std::vector<int> rates;for(int d=7000;d<=16000;d+=500)rates.push_back(d);
 std::vector<I> worst(rates.size(),-INT64_MAX), second(rates.size(),-INT64_MAX), global(rates.size(),0);
 for(I a=0;a<=N;a+=BS){
   I stop=std::min(a+BS,N+1);
   std::vector<bool>s(stop-a,true);if(!a)s[0]=s[1]=false;
   for(int p:ps){if(I(p)*p>=stop)break;for(I v=std::max(I(p)*p,(a+p-1)/p*p);v<stop;v+=p)s[v-a]=false;}
   for(I v=a;v<stop;v++){
     bool jump=s[v-a];
     if(jump)sum+=logup(v);
     if(ptr<powers.size() && powers[ptr].first==v){sum+=logup(powers[ptr++].second);jump=true;}
     if(jump || v==start || v==2*start)for(size_t j=0;j<rates.size();j++){
       I delta=sum-v*Q-(v*Q)/rates[j];
       global[j]=std::max(global[j],delta);if(v>=start)worst[j]=std::max(worst[j],delta);if(v>=2*start) second[j]=std::max(second[j],delta);
     }
   }
   if(sum<0||sum>=I(1)<<59)throw std::runtime_error("overflow");
 }
 for(size_t j=0;j<rates.size();j++){I w=worst[j];I A=w/Q+(w%Q>0);
 I w2=second[j]; std::cout<<rates[j]<<" "<<A<<" "<<(w2/Q+(w2%Q>0))<<" "<<(global[j]+Q-1)/Q<<"\n";}
}
