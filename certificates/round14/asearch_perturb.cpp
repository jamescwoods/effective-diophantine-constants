// Floating exploratory lower sums for perturbed profiles. Kept out of proof.
#define main grid_main
#include "asearch.cpp"
#undef main
struct Box{double l,r;};
vector<Box> cells(double x, double y,double z,double u0,double u1) {
 constexpr double a=13./27.,b=14./27.;
 vector<double> knots{0,27};
 for(int i=1;i<27;i++)knots.push_back(i);
 for(auto [v,alpha,shift] : vector<tuple<double,double,double>>{{a,.5,x},{b,0.,y},{b,0.,z}}){
  double d=shift*(shift>=0?u0:u1)-alpha;
  for(int h=(int)ceil(d);h<=27*v+d;h++){
   double kk=(h-d)/v;if(kk>1e-10 && kk<27-1e-10)knots.push_back(kk);
  }
 }
 sort(knots.begin(),knots.end());vector<Box> res;
 double v=x+y+z;double orig=v*(v>=0?u1:u0);
 for(unsigned i=1;i<knots.size();i++){
  double l=knots[i-1],r=knots[i];if(l>r-1e-10)continue;
  double m=(l+r)/2, up=(.5+floor(a*m+x*(x>=0?u0:u1)-.5)+floor(b*m+y*(y>=0?u0:u1))+floor(b*m+z*(z>=0?u0:u1))-floor(m)-orig)/(14./27.);
  r=min(up,r);if(r>l+1e-13)res.push_back({l,r});
 }
 return res;
}
double mass(double x,double y,double z,double e,double tol=1./256.,double limit=12.,long long J=4096){
 long long last=(long long)(limit/(27*e)),h=128;double sum=credit(13./27.+x*e,14./27.+y*e,14./27.+z*e,27*h);
 while(h<last){
 long long w=min(last,h+max(1LL,(long long)(tol*min(double(h),1./(27*e)))));
 auto ch=cells(x,y,z,27*e*h,27*e*w);
 for(auto [l,r]:ch) {
 if(h<J){for(long long i=h;i<min(J,w);i++){double LL=27*i+l,RR=27*i+r;if(LL<.999999)continue;sum+=(r-l)/(LL*RR);}}
 if(w>J){long long i=max(h,J);double LL=27*i+r,RR=27*w+r;sum+=(r-l)*(w-i)/(LL*RR);}
 }
 h=w;
 }
 return sum;
}
int main(int argc,char**argv){
 double q=argc>1?atof(argv[1]):256.,limit=argc>2?atof(argv[2]):12.;
 for(auto [x,y]:vector<pair<double,double>>{{1,1},{1,0},{0,1},{13./27.,14./27.},{1,-1},{-1,1},{-.5,1},{1,-.5}}){
  for(double e:{.000001,.00000025,.0000001,.00000004,.000000015,.000000005}){
   double v=13./27.+x*e,w=14./27.+y*e;
   double U=max(opt(0,25,v,w,w,true),opt(25,49,v,w,w,true)),V=opt(1225.,1e5,v,w,w,false);
   double cc=max(1.,2*(v+2*w-1))+max(0.,4-7*w)*log(2.)+max(0.,1-2*w)*log(3.)+max(0.,2-2*v-2*w)*log(35.)-mass(x,y,y,e,1/q,limit);
   printf("%g %g %.9g %.12f\n",x,y,e,(V+cc)/(-U-cc));fflush(stdout);
  }
 }
}
