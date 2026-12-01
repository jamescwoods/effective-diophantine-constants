// Numerical discovery only, using endpoint factors without auxiliary polynomials.
// g++ -O3 -std=c++17 bexact_pure.cpp -o /tmp/diag && /tmp/diag
#include <array>
#include <cmath>
#include <cstdio>
#include <algorithm>
#include <numeric>
#include <vector>
using namespace std;
using Triple=array<int,3>;
int vp(int x,int p) { int v=0; while(x%p==0){++v;x/=p;}return v; }
double U(double x,const Triple &a,const Triple &w,int b) {
    double y = -log(fabs(x));
    for(int j=0;j<3;++j)y += double(w[j])/b*log(fabs(x-a[j]));
    return y;
}
double deriv(double x,const Triple&a,const Triple&w,int b){
    double y=-1;
    for(int j=0;j<3;++j)y+=double(w[j])/b*(x/(x-a[j]));
    return y;
}
double root(double l,double r,const Triple&a,const Triple&w,int b) {
    for(int t=0;t<50;++t){
        double m=(l+r)/2;
        if(deriv(m,a,w,b)>0)l=m; else r=m;
    }
    return (l+r)/2;
}
double credit(const Triple &w,int b) {
    // At s=n/p, use period 1. Each chamber is assembled exactly up to float round-off.
    static vector<double> vs;
    vs.clear(); vs.push_back(0.); vs.push_back(1.);
    for(int a: {w[0],w[1],w[2],b})
        for(int k=1;k<a;++k) vs.push_back(double(k)/a);
    sort(vs.begin(),vs.end());
    double d=w[0]+w[1]+w[2]-b, ans=0.,start=1./b;
    for(size_t i=1;i<vs.size();++i) {
        double a=vs[i-1], h=vs[i]; if(h-a<1e-12)continue;
        double m=(a+h)/2;
        double z=floor(w[0]*m)+floor(w[1]*m)+floor(w[2]*m)-floor(b*m);
        if(d>0)h=min(h,z/d); else if(z<=0)continue;
        if(h<=a+1e-12)continue;
        double l=max(start,a);
        if(h>l)ans+=1/l-1/h;
        for(int j=1;j<=32;++j)ans+=(h-a)/((j+a)*(j+h));
        // Midpoint approximation beyond 32 periods. This is a numeric screen.
        ans+=(h-a)/(32.5+(a+h)/2.);
    }
    return ans/b;
}
int main() {
  for(Triple a: {Triple{2,4,5},Triple{4,5,10},Triple{4,5,8},Triple{5,8,10}}) {
    double best=1e30, hmax=-1e30, uBest=0,cBest=0,dBest=0,scBest=0; Triple wt{},wsc{}; int Bt=0,Bs=0,num=0,ncon=0;
    for(int b=2;b<=20;++b)for(int i=1;i<2*b;++i)for(int j=1;i+j<2*b;++j)
    for(int l=max(1,b-i-j);i+j+l<=2*b;++l) {
        Triple w{i,j,l}; if(gcd(gcd(i,j),gcd(l,b))!=1)continue;
        ++num;
        double u=-1e100;
        for(int q=0;q<2;++q)u=max(u,U(root(a[q],a[q+1],a,w,b),a,w,b));
        double c=i+j+l==b ? 0 : U(root(-100000,0,a,w,b),a,w,b);
        double norm=1;
        for(int p:{2,5}) {
              int r=0;for(int z:a)r=max(r,vp(z,p));
              int v=0;for(int q=0;q<3;++q)v+=w[q]*vp(a[q],p);
              norm+=max(0.,r-double(v)/b)*log(double(p));
        }
        double cv=credit(w,b),h=-u-norm+cv;
        if(h>hmax){hmax=h;wt=w;Bt=b;uBest=u;cBest=c;dBest=cv;}
        if(h>0){
           ++ncon; double score=(c+norm-cv)/h;
           if(score<best){best=score;wsc=w;Bs=b;scBest=cv;}
        }
    }
    printf("%d %d %d | profiles %d contracting %d | best h %.9f (%d,%d,%d;%d) credit %.9f | best ratio %.9g (%d,%d,%d;%d) credit %.9f\n",
           a[0],a[1],a[2],num,ncon,hmax,wt[0],wt[1],wt[2],Bt,dBest,
           best,wsc[0],wsc[1],wsc[2],Bs,scBest);
  }
}
