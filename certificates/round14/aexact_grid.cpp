// Lower bound on the *ideal* common-support score, integer arithmetic only.
// Read lower and upper natural-log enclosures, scaled by 10^10, from stdin.
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <cstdlib>
#include <iostream>
#include <numeric>
using Z=std::int64_t;
using W=__int128_t;
constexpr Z S=10000000000LL;
Z down[1226],up[1226];
Z ceilpos(W u,W v) {assert(u>=0 && v>0);return (u+v-1)/v;}
Z fl(Z u,Z v) {return (u>=0)?u/v:-((-u+v-1)/v);}
int main(int argc,char**argv){
  int nom=argc>1?std::atoi(argv[1]):405,den=argc>3?std::atoi(argv[3]):100,top=argc>2?std::atoi(argv[2]):60;
  assert(0<nom && nom<=410*den/100 && nom<=4100000 && 2<=top && top<=60);
  for(int j=1;j<=1225;++j){int i;std::cin>>i>>down[j]>>up[j];assert(i==j && up[j]-down[j]<=2);}
  std::array<Z,8>hits{};Z num=0,miss=0;
  for(int B=2;B<=top;++B)for(int a=1;a<B;++a)for(int b=1;b<B;++b)
     for(int c=std::max(1,B+1-a-b);c<std::min(B,2*B-a-b);++c) {
    if(std::gcd(std::gcd(a,b),std::gcd(c,B))>1)continue;
    ++num;
    int z=a+b+c,h=z-B,D=std::max(B,2*h);
    // Rate bounds on the scale B*S. Integer division only occurs on a positive term.
    Z V=(Z(h)*(a*down[1225]+b*down[1200]+c*down[1176]))/z
         +z*down[z]-h*up[h]-B*up[B];
    Z U=INT64_MIN;
    for(int t:{7,9,10,11,12,13,14,16,18,20,31,33,35,37,38,39,40,41,43,45,47})
       U=std::max(U,a*down[t]+b*down[std::abs(t-25)]+c*down[49-t]-B*up[1225-t]);
    Z cont=std::max(0,4*B-4*b-3*c)*down[2]+std::max(0,B-b-c)*down[3]+
       2*std::max(0,B-a-b)*down[5]+2*std::max(0,B-a-c)*down[7];
    auto succeeds=[&](Z saving){
      // saving is rounded upwards on scale S. This numerator is a lower bound
      // for V+(nom/den)U+(1+nom/den)C, in units 1/(den*B*S).
      return W(den)*V+W(nom)*U+W(den+nom)*(D*S+cont-B*saving)>0;
    };
    if(succeeds(ceilpos(Z(D)*S,B))){++hits[0];continue;}
    Z X=std::lcm(std::lcm(Z(2*a),Z(b)),std::lcm(Z(c),Z(2*h)));
    Z L=B*X,lo=L/D, mass=0;assert(lo*D==L);
    int stage=0;
    for(int end:{4,8,32,128,512,2048,8192}){
      ++stage;
      while(lo<end*X){
        Z fa=fl(2*a*lo-L,2*L),fb=b*lo/L,fc=c*lo/L,fi=lo/X;
        Z next=std::min({Z(end)*X, (2*fa+3)*(L/(2*a)),(fb+1)*(L/b),(fc+1)*(L/c),(fi+1)*X});
        assert(lo<next);
        Z rt=std::min(next,(2*(fa+fb+fc-fi)+1)*(L/(2*h)));
        if(lo<rt)mass+=ceilpos(W(X)*(rt-lo)*S,W(rt)*lo);
        lo=next;
      }
      if(succeeds(mass+ceilpos(S,end))){++hits[stage];break;}
      if(stage==7){if(miss<15)std::cout<<"unresolved "<<a<<" "<<b<<" "<<c<<" "<<B<<"\n";++miss;}
    }
  }
  std::cout<<"threshold "<<nom<<"/"<<den<<" candidates "<<num<<" unresolved "<<miss<<"\nstages none, 4, 8, 32, 128, 512, 2048, 8192:";
  for(Z cnt:hits)std::cout<<" "<<cnt;
  std::cout<<"\n";
  if(!miss){assert(std::accumulate(hits.begin(),hits.end(),Z(0))==num);return 0;}return 1;
}
