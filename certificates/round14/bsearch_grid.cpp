// Numerical profile discovery. Every reported winner must be certified separately.
#include <algorithm>
#include <array>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <queue>
#include <vector>
using namespace std;
struct Hit {double sc; array<int,5> v; bool operator<(const Hit& b) const{return sc<b.sc;}};
struct Scanner {
  priority_queue<Hit> keep;
  static constexpr int tops=320;
  double ld[4][4], lm[4], lr=log(54.);
  long long trials=0;
  Scanner(){
    array<double,4> pts{37.5,42.5,46.5,-54};
    for(int j=0;j<4;j++){
      int q=0; for (int x:{36,40,45,48}) ld[j][q++]=log(fabs(pts[j]-x));
      lm[j]=log(fabs(pts[j]));
    }
  }
  void test(int B, array<int,4> ws) {
    ++trials;
    double w[4];int sum=0;
    for (int i=0;i<4;i++){w[i]=ws[i]/double(B); sum+=ws[i];}
    if(sum<=B||sum>2*B)return;
    double defect=(max(0.,4-2*w[0]-3*w[1]-4*w[3])*log(2.)+max(0.,2-2*w[0]-2*w[2]-w[3])*log(3.)+max(0.,1-w[1]-w[2])*log(5.));
    double u=-1e99,c=0;
    for(int j=0;j<4;j++){
      double v=-lm[j];for(int i=0;i<4;i++)v+=w[i]*ld[j][i];
      if(j==3)c=v;else u=max(u,v);
    }
    // Thresholds are heuristic speed filters, not completeness certificates.
    if(u+1+defect>-.08)return;
    int ptr[5];double at[5];
    for(int i=0;i<4;i++){ptr[i]=1+int(floor(w[i]));at[i]=ptr[i]/w[i];}
    int k=1;double l=1,cr=0;double ds=sum/double(B)-1;
    for(;;){
      double hi=k+1;for(int i=0;i<4;i++)hi=min(hi,at[i]);
      int s=0;for(int i=0;i<4;i++)s+=ptr[i]-1;
      double end=min(hi,(s-k)/ds);
      if(end>l)cr+=1/l-1/end;
      l=hi;if(l>=30)break;
      if(hi+1e-10>=k+1)k++;
      for(int i=0;i<4;i++)if(hi+1e-10>=at[i]){ptr[i]++;at[i]=ptr[i]/w[i];}
    }
    double h=-u-1-defect+cr;
    if(h<=0)return;
    double sc=(c+1+defect-cr)/h;
    if(keep.size()==tops && sc>=keep.top().sc)return;
    keep.push({sc,{B,ws[0],ws[1],ws[2],ws[3]}});
    if(keep.size()>tops)keep.pop();
  }
};
int main(){
Scanner t;
for(int B=5;B<=60;B++){
for(int a=1;a<2*B;a++)for(int b=1;a+b<2*B;b++)
for(int c=1;a+b+c<2*B;c++)for(int d=max(1,B+1-a-b-c);d<=2*B-a-b-c;d++)
t.test(B,{a,b,c,d});
}
printf("profiles %lld\n",t.trials);vector<Hit> ordered;
while(t.keep.size()){ordered.push_back(t.keep.top());t.keep.pop();}
reverse(ordered.begin(),ordered.end());
for(auto t:ordered){printf("%.9f",t.sc);for(int x:t.v)printf(" %d",x);puts("");}
}
