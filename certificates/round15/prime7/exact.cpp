// Exact ideal bare endpoint-only chamber ceiling. The scan has no floating tests.
#include <algorithm>
#include <array>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <iostream>
#include <fstream>
#include <map>
#include <unordered_map>
#include <numeric>
using namespace std;
using I=int64_t;using A=array<int,4>;
static const I Q=10000000;
// A breakpoint l/r in the s-coordinate; its reciprocal is p/(Bn).
struct R{int l,r;};
bool lt(R a,R b){return I(a.l)*b.r<I(b.l)*a.r;}
R mn(R a,R b){return lt(a,b)?a:b;}
I ceildiv(I a,I b){return (a+b-1)/b;}
I m_upper(A w,int B,int U){
 int sum=accumulate(w.begin(),w.end(),0);int off[4];
 // All w<=B: s<1 yields sum frac(wi*s/B)>=frac(s) for T>=B.
 R left={1,1};int k=1,tot=0;
 for(int i=0;i<4;i++){off[i]=w[i]/B;tot+=off[i];}
 I result=ceildiv(Q,U);
 while(lt(left,{U,1})){
  R hi={min(U,k+1),1};
  for(int i=0;i<4;i++)hi=mn(hi,{B*(off[i]+1),w[i]});
  R cut=mn(hi,{B*(tot-k),sum-B});
  if(lt(left,cut)){
   I num=I(left.r)*cut.l-I(left.l)*cut.r;
   result+=ceildiv(Q*num,I(left.l)*cut.l);
  }
  if(hi.l==(k+1)*hi.r)k++;
  for(int i=0;i<4;i++)if(B*(off[i]+1)*hi.r==w[i]*hi.l){off[i]++;tot++;}
  left=hi;
 }
 return result;
}
int val(int n,int p){int r=0;while(n%p==0){r++;n/=p;}return r;}
int main(int argc,char**argv){
 if(argc!=4 && argc!=5)return 1;int buffer=argc==5?atoi(argv[4]):0;int e0=atoi(argv[1]);int maxB=atoi(argv[2]);bool near=atoi(argv[3]);
 if(maxB<2 || maxB>60)return 1;
 A es=e0==21?A{21,24,27,28}:e0==54?A{54,56,63,72}:e0==64?A{54,56,63,64}:A{56,63,72,84};
 A cen=e0==21?A{75,83,47,25}:e0==54?A{19,36,64,57}:A{31,36,47,33};
 ifstream in("logs"+to_string(e0)+".txt");if(!in)return 1;
 I lp[3],v[45][5];for(I&x:lp)in>>x;for(auto&r:v)for(I&x:r)in>>x;if(!in)return 1;
 int ps[]={2,3,7},r[3]={},cm[3][4];
 for(int i=0;i<3;i++)for(int j=0;j<4;j++)r[i]=max(r[i],cm[i][j]=val(es[j],ps[i]));
 long long ct=0,bad=0;int unresolved=0;I low=Q*1000,exlow=Q*1000;A lw,ew;int lb,eb;
 // integer lower bounds of U+C, C=max(1,T/B-1)+endpoint logs.
 for(int B=2;B<=maxB;B++){
  unordered_map<uint64_t,array<I,4>> memo;
  A l,t;
  for(int i=0;i<4;i++){
   l[i]=near?max(1,(B*(cen[i]-23))/100):1;
   t[i]=near?min(B,(B*(cen[i]+23)+99)/100):B;
  }
  for(int a=l[0];a<=t[0];a++)for(int b=l[1];b<=t[1];b++)
  for(int c=l[2];c<=t[2];c++)for(int d=max(l[3],B+1-a-b-c);d<=t[3] && a+b+c+d<=3*B;d++){
   if(gcd(gcd(a,b),gcd(c,gcd(d,B)))>1)continue;A w={a,b,c,d};ct++;int s=a+b+c+d;
   I cl=Q*max(B,s-B);
   for(int i=0;i<3;i++){int pc=B*r[i];for(int j=0;j<4;j++)pc-=w[j]*cm[i][j];cl+=lp[i]*max(0,pc);}
   // U is upper bound parameter in analytic proof; exact global max is >= all sampled evaluations.
   I u=-1000000000000;
   for(int j=0;j<45;j++){I x=-B*v[j][4]+a*v[j][0]+b*v[j][1]+c*v[j][2]+d*v[j][3];u=max(u,x);}
   I tol=cl+u;
   // coarse initial enclosure: no chamber for s< B/max(w_i).
   I upper=ceildiv(Q*max(max(a,b),max(c,d)),B);if(tol>B*(upper+buffer))continue;
   A key=w;sort(key.begin(),key.end());uint64_t id=0;for(int v0:key)id=id*64+v0;
   auto &m=memo[id];bool done=false;int levels[]={6,24,100,512};
   for(int j=0;j<4;j++){
    if(!m[j])m[j]=m_upper(key,B,levels[j]);
    upper=min(upper,m[j]);if(tol>B*(upper+buffer)){done=true;break;}
   }
   if(done)continue;
   // Universal positive coefficient bound V >= (T/B-1) ln(e_min):
   // at R>=e_min use (R+e_i)^wi>=R^wi, at R<=e_min use (R+e_i)^wi>=emin^wi.
   // take ln(e_min)>=3 for every e0. If upper bound H>0 but 116H < V+C-mass, score>116.
   ++unresolved;
   if(116*(B*upper-tol) < 3*Q*(s-B)+cl-B*upper)continue;
   bad++; if(bad<=5)cout<<"unresolved target 116 "<<e0<<" "<<B<<" "<<a<<" "<<b<<" "<<c<<" "<<d<<"\n";
  }
 }
 cout<<e0<<" B<="<<maxB<<" near "<<near<<" target in ten-millionths "<<buffer<<" checked "<<ct<<" lacks sign proof "<<unresolved<<" potentially <=116 "<<bad<<"\n";
 return 0;
}
