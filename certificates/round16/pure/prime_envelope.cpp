// Rigorous finite upper envelope for psi(x), all real x <= 2^29.
// Multiplication bounds: basic fixed-point operations use uint64 (<2^62),
// a complete psi sum uses <2^64 by explicit guards; comparison uses uint128.
#include <vector>
#include <tuple>
#include <algorithm>
#include <cassert>
#include <cstdint>
#include <iostream>
using U=uint64_t;using B=__int128_t;
const U scale=1ull<<28,grid=1ull<<15,limit=1ull<<29;
U ceiling(U a,U b){return a/b+(a%b!=0);}
U upmul(U a,U b){assert(a<=scale && b<=scale);return ceiling(a*b,scale);}
U logcell(U i){
    // log(1+i/grid) = 2*atanh(i/(2grid+i)). Positive geometric tail.
    U z=ceiling(scale*i,2*grid+i), t=z, z2=upmul(z,z),s=0;
    for (U k=0;k<20;++k){s+=ceiling(t,2*k+1);t=upmul(t,z2);}
    assert(z2<=scale/8);return 2*(s+t); // tail <= t/(41*(1-z²)) < t
}
int main(){
    std::vector<U> tbl(grid+1);for(U i=0;i<=grid;++i)tbl[i]=logcell(i);
    auto lg=[&](U p){
        U e=63-__builtin_clzll(p), t=1ull<<e;
        U off=(p-t)*grid, i=off/t, rem=off-i*t;
        assert(i<grid && rem<t && scale*rem<(1ull<<59));
        return e*tbl[grid]+tbl[i]+ceiling(scale*rem,(grid+i)*t);
    };
    std::vector<bool> comp(limit/2+1,false);
    for(U p=3;p*p<=limit;p+=2)if(!comp[p>>1])
        for(U n=p*p;n<=limit;n+=2*p)comp[n>>1]=true;
    std::vector<std::pair<U,U>> powers;
    for(U p=2;p*p<=limit;++p)if(p==2 || (p%2 && !comp[p>>1])){
        U at=p*p,price=lg(p);
        do{powers.push_back({at,price}); if(at>limit/p)break;at*=p;}while(true);
    }
    std::sort(powers.begin(),powers.end());
    const U den[]={4000,5000,8000,10000,12500,16000,20000,24000};
    U sum=0,highest[8]={},where[8]={},primecount=0;
    auto step=[&](U n,U price){
        assert(sum<=UINT64_MAX-price);sum+=price;
        for(int j=0;j<8;++j){
            B excess=B(den[j])*sum-B(den[j]+1)*n*scale;
            if(excess>B(highest[j])*den[j]*scale){
                B a=(excess+B(den[j])*scale-1)/(B(den[j])*scale);
                assert(a<=UINT64_MAX);highest[j]=U(a);where[j]=n;
            }
        }
    };
    U i=0;step(2,lg(2));primecount++;
    for(U n=3;n<=limit;n+=2){
        while(i<powers.size() && powers[i].first<=n){step(powers[i].first,powers[i].second);++i;}
        if(!comp[n>>1]){step(n,lg(n));primecount++;}
    }
    while(i<powers.size()){step(powers[i].first,powers[i].second);++i;}
    // Since .94² * den² < 2^29 the published square-root envelope covers infinity.
    static_assert(94ull*94*24000ull*24000ull<10000ull*limit);
    std::cout<<"cutoff "<<limit<<" primes "<<primecount<<" higher powers "<<powers.size()<<" fixed sum "<<sum<<"\n";
    const U expect[]={394,566,824,1081,1513,2054,2812,3729};
    for(int j=0;j<8;++j){assert(highest[j]==expect[j]);std::cout<<"den "<<den[j]<<" offset "<<highest[j]<<" first attainer "<<where[j]<<"\n";}
}
