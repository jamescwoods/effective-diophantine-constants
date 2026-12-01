#include <iostream>
#include <vector>
#include <algorithm>
#include <utility>
#include <cstdint>
using I=int64_t; using B=__int128_t; using P=std::pair<I,I>;
int main(){
 I den,count;std::cin>>den>>count;std::vector<P> slots={{0,den-1}};
 for(I i=0;i<count;++i){I w,d;std::cin>>w>>d;if(d<=1)continue;
  std::vector<P> out;
  auto push=[&](I l,I h){if(l>h)return;if(out.size()&&out.back().second>=l-1)out.back().second=std::max(h,out.back().second);else out.emplace_back(l,h);};
  for(auto [lo,hi]:slots){
   I n1=B(w)*lo/den,n2=B(w)*(hi+1)/den;
   for(I n=n1;n<=n2;++n){
     // Keep every j whose closed [j,j+1] meets [n den/w,(n+1/d)den/w].
     I lb=(B(n)*den+w-1)/w-1,ub=(B(n*d+1)*den)/(B(w)*d);
     push(std::max(lo,lb),std::min(hi,ub));
   }
  }
  slots.swap(out);I sum=0;for(auto v:slots)sum+=v.second-v.first+1;std::cerr<<w<<" "<<d<<" : "<<slots.size()<<" "<<sum<<"\n";
 }
 for(auto [l,h]:slots)std::cout<<l<<" "<<h<<"\n";
}
