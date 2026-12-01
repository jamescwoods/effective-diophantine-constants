/* Diagnostic only. Logarithms and weighted saddle evaluations use double.
   Exhausts positive triples with 1<sum(w)<2 at common denominators 2..60.
   Bounds at test points and a tail integral are floating-point pruning devices. */
#include <cmath>
#include <cstdio>
#include <algorithm>
#include <numeric>
#include <vector>
#include <tuple>
#include <cstdlib>
using namespace std;
struct Prof {int B,a,b,c;};
double peak(double t,double a,double b,double c){return a*log(abs(t))+b*log(abs(t-25))+c*log(abs(t-49))-log(abs(t-1225));}
double opt(double l,double h,double a,double b,double c,bool physical){
 for(int i=0;i<49;i++){double t=(l+h)/2, d=a/t+b/(t-25)+c/(t-49)-1/(t-1225);
 if((d>0)==physical)l=t;else h=t;}
 return peak((l+h)/2,a,b,c);}
double credit(double a,double b,double c,int cut) {
 double t=a+b+c-1, low=1/max(1.,2*t), ans=0.;
 while(low<cut-1e-9){
   const double m=low+1e-9,A=floor(a*m-.5),B=floor(b*m),C=floor(c*m),F=floor(m);
   const double up=min({double(cut),(A+1.5)/a,(B+1)/b,(C+1)/c,F+1});
   const double R=min(up,(A+B+C-F+.5)/t);
   if(R>low)ans+=1/low-1/R;
   low=up;
 }
 return ans;
}
int main(int argc,char **argv){
 int Max=argc>1?atoi(argv[1]):60;
 vector<pair<double,Prof>> survivors;
 long long tested=0, fine=0;
 double top=4.06;
 for(int B=2;B<=Max;B++)for(int a=1;a<B;a++)for(int b=1;b<B;b++)for(int c=max(1,B+1-a-b);c<min(B,2*B-a-b);c++){
  if(gcd(gcd(B,a),gcd(b,c))>1)continue;
  tested++;double x=a/double(B),y=b/double(B),z=c/double(B),L=max(1.,2*(x+y+z-1));
  double content=max(0.,4.-4*y-3*z)*log(2.)+max(0.,1.-y-z)*log(3.)+max(0.,2.-2*x-2*y)*log(5.)+max(0.,2.-2*x-2*z)*log(7.);
  double U=max(peak(10.,x,y,z),peak(39.,x,y,z));
  // lower bound on coefficient infimum over permissible T via root solve on the extended exterior.
  double l=1225.,h=200000;
  double V=opt(l,h,x,y,z,false);
  if(content+L-1.2+U>=0. || V+content+L-1.2>top*(-U-content-L+1.2))continue;
  U=max(opt(0,25,x,y,z,true),opt(25,49,x,y,z,true));
  for(int cut: {5,30,300}){
   const double d=credit(x,y,z,cut), cl=content+L-d-1./cut;
   if(cl+U>=0 || (V+cl)/(-U-cl)>top)break;
   if(cut==300){
    fine++;
    const double d2=credit(x,y,z,2400), cc=content+L-d2,sc=(V+cc)/(-U-cc);
    survivors.push_back({sc,{B,a,b,c}});
    if(sc<top)top=sc;
   }
  }
 }
 sort(survivors.begin(),survivors.end(),[](auto l,auto r){return l.first<r.first;});
 printf("tested %lld survived %lld\n",tested,fine);
 for(int i=0;i<min(20,(int)survivors.size());++i){auto [s,p]=survivors[i];printf("%.10f B=%d a,b,c=%d,%d,%d\n",s,p.B,p.a,p.b,p.c);}
}
