// Exact finite prime sums for the pi prefactor bridge.
// upper/lower logarithms and all interpolation bounds use directed integers.
#include <vector>
#include <fstream>
#include <iostream>
#include <algorithm>
#include <cmath>
#include <cstdint>
#include <stdexcept>
#include <string>
using i64=int64_t;using I=__int128_t;using u64=uint64_t;
const i64 Q=1<<27,cap=1<<29;
I up(I a,I b){return (a+b-1)/b;}
int bits(i64 n){return 64-__builtin_clzll(n);}
i64 isqrt(i64 n){i64 k=std::sqrt((double)n);while(I(k+1)*(k+1)<=n)++k;while(I(k)*k>n)--k;return k;}
struct Row{i64 lower,upper;};
std::vector<Row> grid;
i64 loPsi[62], extra[62];
std::vector<std::pair<i64,i64>> pp;
i64 index_of(i64 n){if(n<(1<<20))return n;int h=bits(n)-1;return (i64(h-19)<<20)+((n-(1ll<<h))>>(h-20));}
void table(const char* name){
 std::ifstream in(name);std::vector<i64> mant(8192);i64 L;in>>L;for(auto&x:mant)in>>x;if(!in)throw std::runtime_error("lookup");
 const int block=1<<19;std::vector<int> primes;
 for(int p=2;p*p<=cap;p++){bool ok=true;for(int f:primes){if(f*f>p)break;if(p%f==0){ok=false;break;}}if(ok)primes.push_back(p);}
 i64 low=0,high=0;grid.reserve(index_of(cap)+2);
 for(int a=0;a<cap;a+=block){
  std::vector<bool>s(block,true);if(!a){s[0]=s[1]=false;}
  for(int p:primes){int st=std::max(p*p,(a+p-1)/p*p);for(int b=st;b<a+block;b+=p)s[b-a]=false;}
  for(int b=0;b<block;b++){
   int x=a+b;
   if(s[b]){
    int h=bits(x)-1; i64 idx=((i64(x)<<13)>>h)-8192;
    i64 rem=(i64(x)<<13)-((8192+idx)<<h), den=(8192+idx)<<h;
    i64 lin=rem*Q/den;
    i64 l=h*L+mant[idx]+lin-lin/16384-2;
    i64 v=h*(L+1)+mant[idx]+lin+4;
    // atanh fixed-point LUT error < 2 units; Taylor remainder charged by lin/16384.
    low+=l;high+=v;
    if(x<=23171)for(i64 p=i64(x)*x;p<=cap;p*=x)pp.emplace_back(p,v);
   }
   if((i64)grid.size()==index_of(x))grid.push_back({low,high});
  }
 }
 grid.push_back({low,high}); // cap is composite, hence value at endpoint is unchanged.
 std::sort(pp.begin(),pp.end());i64 c=0;for(auto&r:pp){c+=r.second;r.second=c;}
}
I theta(i64 x,bool upper){
 if(x<cap){auto i=index_of(x);return upper?grid[i+1].upper:grid[i].lower;}
 if(upper)return up(I(x)*Q*100000002,100000000);
 // Broadbent Table 8 for psi, and Rosser-Schoenfeld (3.36).
 i64 den=x>=(1ll<<44)?1000000:x>=(1ll<<37)?125000:9000;
 return std::max(I(x)*Q*(den-1)/den, I(x)*Q-(I(x)*extra[bits(x)-1]+((1ll<<38)-1))/(1ll<<38));
}
I psi(i64 x){
 if(x<cap){
  auto it=std::upper_bound(pp.begin(),pp.end(),std::make_pair(x,INT64_MAX));
  return theta(x,true)+(it==pp.begin()?0:std::prev(it)->second);
 }
 return std::min(theta(x,true)+I(1427)*Q*(isqrt(x)+1)/1000+1,I(x)*Q+up(I(x)*loPsi[bits(x)-1],1ll<<38));
}
I deletion(i64 n,int T){
 // 1/2 <= {n/p} < 2/3; the lower prime endpoint is open.
 const i64 sq=std::max(i64(37),isqrt(4*n+10)); I sum=0;
 for(int h=0;h<T;h++){
    i64 lo=(3*n)/(3*h+2), hi=(2*n)/(2*h+1);
    if(hi<=sq)break;
    I term=theta(hi,false)-theta(std::max(lo,sq),true);
    if(term>0)sum+=term;
 }
 return sum;
}
// In each interval of prime sizes, floor(2A/p) and floor(C/p) are fixed.
// The generous +8 covers all three moment exponents, including half endpoints.
I bai_deletion(i64 a,i64 c,i64 d,int tmax){
 i64 low=std::max({isqrt(d),i64(37),a/tmax});
 I sum=0; i64 last_hi=0,last_lo=0;
 auto close=[&](){ if(last_hi){I term=theta(last_hi,false)-theta(last_lo,true);if(term>0)sum+=term;} };
 for(i64 hi=d;hi>low;){
   i64 u=2*a/hi,v=c/hi;
   i64 bot=std::max({2*a/(u+1),c/(v+1),low});
   i64 w=2*((u+1)/2+2*u-v)-1;
   if(w>0){
     i64 cut=std::max(bot,2*(5*a-c+8)/w);
     if(cut<hi){if(hi!=last_lo){close();last_hi=hi;}last_lo=cut;}
   }
   hi=bot;
 }
 close();return sum;
}
struct Sample{I q,i;i64 n;};
std::string dec(I a){if(a<0)return "-"+dec(-a);if(a<10)return std::string(1,char('0'+a));return dec(a/10)+char('0'+a%10);}
int main(int argc,char**argv){
 if(argc!=5)return 2;
 table(argv[1]);
 // Corollary 15.1 (A.30), with b=ln x, ln(11)<b<=19ln10 on our analytic finite range.
 // |psi(x)-x| <= (0.94/sqrt(x)+1.93378e-8)*x; subtract <=1.42620 sqrt(x) for theta.
 for(int h=29;h<57;h++){
   i64 rt=isqrt(1ll<<h);
   I d=I(Q)*(1ll<<38);
   loPsi[h]=up(d,50000000)+up(94*d,100*rt);
   extra[h]=up(d,50000000)+up(237*d,100*rt);
 }
 int step=atoi(argv[2]),tmax=atoi(argv[3]);int cut=atoi(argv[4]);const i64 end=1ll<<49;const i64 ln2lo=93032639;
 std::vector<Sample> samples;
 for(i64 n=(1ll<<cut)/13;n<=end;){
   // c is an upper bound in Q=2^27 units on the log of the clearing factor.
   I c=psi(4*n+10)-deletion(n,tmax)-I((5*n)/2)*ln2lo;
   I bq=up(I(n)*Q*9992034,1000000)+c+100*I(Q);
   I bi=I(n)*Q*35247729/10000000-c-100*I(Q);
   samples.push_back({bq,bi,n});
   i64 a=n, cB=(5570*a+1856)/1857, d=std::max(cB,2*(5*a-cB)+4);
   I clear=psi(d)-bai_deletion(a,cB,d,tmax)-I((20*a-5*cB)/2)*ln2lo;
   I cost=up(I(a)*Q*5570*3331943987,1857ll*1000000000)+clear+100*I(Q);
   I small=I(a)*Q*5570*11745439412/(I(1857)*10000000000)-clear-100*I(Q);
   samples.push_back({cost,small,n});
   n+=std::max(i64(1),n/(n<(1ll<<34)?step:step/2));
 }
 std::sort(samples.begin(),samples.end(),[](const Sample&a,const Sample&b){return a.q<b.q;});
 I cur=(1ll<<cut)*I(ln2lo),worst=0; i64 wn=0;int kept=0;
 for(const auto&s:samples)if(s.i>cur){
  I rate=up(10000000*s.q,cur);
  if(rate>worst){worst=rate;wn=s.n;}cur=s.i;kept++;
 }
 std::cout<<"T="<<tmax<<" mesh=1/"<<step<<" sample count "<<samples.size()<<" records "<<kept<<" max linear exponent *1e7 "<<dec(worst)<<" attained near n="<<wn<<" certified final ln(q) >= "<<dec(cur/Q)<<std::endl;
}
