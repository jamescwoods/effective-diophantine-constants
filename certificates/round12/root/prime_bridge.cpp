// Exact finite prime sums for the Marcovecchio parameter bridge.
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
std::vector<std::pair<i64,i64>> pp, smallp;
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
    // atanh fixed-point LUT error < 2 units; log-mantissa cell width <=128 units.
    low+=l;high+=v;
    if(x<=23171)smallp.emplace_back(x,l);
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
 const int lnum[]={1,1,3},lden[]={6,2,4},rnum[]={3,5,6},rden[]={7,7,7};
 I sum=0;i64 sq=isqrt(7*n);
 for(int h=0;h<T;++h){
  for(int i=0;i<3;++i){
   i64 lo=n*rden[i]/(h*rden[i]+rnum[i]),hi=n*lden[i]/(h*lden[i]+lnum[i]);
   if(hi<=sq)continue;I term=theta(hi,false)-theta(std::max(lo,sq),true);
   if(term>0)sum+=term;
  }
 }
 // For p below the square-root cutoff the SAME permutation must be used
 // at every power of p. Take the maximum only after adding the Legendre sums.
 if(n<=(1ll<<26)){
  for(auto pr:smallp){
   i64 p=pr.first;if(p>sq)break;
   i64 val[8]={};
   for(i64 pk=p;pk<=7*n;){
     for(int d=3;d<=7;d++)val[d]+=d*n/pk;
     if(pk>7*n/p)break;pk*=p;
   }
   i64 d0=val[3]+val[5]+val[7], maxv=d0;
   int perm[]={0,1,2};do{maxv=std::max(maxv,val[3+perm[0]]+val[4+perm[1]]+val[5+perm[2]]);}while(std::next_permutation(perm,perm+3));
   sum+=(maxv-d0)*pr.second;
  }
 }
 return sum;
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
 int step=atoi(argv[2]),tmax=atoi(argv[3]);int cut=atoi(argv[4]);const i64 end=1ll<<48;const i64 ln2lo=93032639;
 std::vector<Sample> samples;
 for(i64 n=(1ll<<cut)/13;n<=end;){
   // c is an upper bound in Q=2^27 units on the log of the clearing factor.
   I c=psi(7*n)-deletion(n,std::min<i64>(tmax,1+isqrt(n/7)))-I(n)*ln2lo; // floor(ln(2) 2^27)
   I bq=up(I(n)*Q*20070258138LL,1000000000)+c+I(22+3*bits(1+n))*Q;
   I bi=I(n)*Q*96168819473LL/10000000000LL-c-I(33+21*bits(1+8*n))*Q;
   samples.push_back({bq,bi,n});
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
