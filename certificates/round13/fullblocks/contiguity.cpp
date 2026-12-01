/* Exact three-moment contiguity for the Gaussian endpoint integrals.
   Build: g++ -O2 -std=c++17 contiguity.cpp -lgmpxx -lgmp -o contiguity */
#include <gmpxx.h>
#include <array>
#include <cstdlib>
#include <iostream>
#include <stdexcept>
using Z=mpz_class;
using Q=mpq_class;
struct Mat { Z a[3][3]; Z d=1; };
Mat id(){ Mat r;for(int i=0;i<3;i++)r.a[i][i]=1;return r; }
void red(Mat &r){
  if(r.d==0)throw std::runtime_error("singular moment matrix");
  if(r.d<0){r.d=-r.d;for(auto &row:r.a)for(auto &v:row)v=-v;}
  Z g=r.d;
  for(auto &row:r.a)for(auto &v:row)if(g!=1)mpz_gcd(g.get_mpz_t(),g.get_mpz_t(),v.get_mpz_t());
  if(g!=1){r.d/=g;for(auto &row:r.a)for(auto &v:row)v/=g;}
}
Mat prod(const Mat &X,const Mat &Y){
  Mat r;r.d=X.d*Y.d;
  for(int i=0;i<3;i++)for(int j=0;j<3;j++)for(int k=0;k<3;k++)
    mpz_addmul(r.a[i][j].get_mpz_t(),X.a[i][k].get_mpz_t(),Y.a[k][j].get_mpz_t());
  red(r);return r;
}
Mat shift(long a,long b,long c,long j){
  long e=2*j+1+2*a;
  long L[4]={625,125,19,-1},B[4]={0,150,44,-2},C[4]={0,25,6,1},v[4];
  for(int i=0;i<4;i++)v[i]=(e+2*i)*L[i]+2*b*B[i]+2*(c+1)*C[i];
  Mat r;r.d=v[3];r.a[0][1]=r.a[1][2]=r.d;
  for(int i=0;i<3;i++)r.a[2][i]=-v[i];red(r);return r;
}
Mat add(const Mat &X,const Mat &Y,long fac){
  Mat r;r.d=X.d*Y.d;
  for(int i=0;i<3;i++)for(int j=0;j<3;j++)r.a[i][j]=X.a[i][j]*Y.d+fac*Y.a[i][j]*X.d;
  red(r);return r;
}
Mat inverse(const Mat &X){
  Mat r;
  for(int i=0;i<3;i++)for(int j=0;j<3;j++)
    r.a[i][j]=X.a[(j+1)%3][(i+1)%3]*X.a[(j+2)%3][(i+2)%3]-X.a[(j+1)%3][(i+2)%3]*X.a[(j+2)%3][(i+1)%3];
  r.d=0;
  for(int k=0;k<3;k++)r.d+=X.a[0][k]*r.a[k][0];
  for(auto &row:r.a)for(auto &v:row)v*=X.d;
  red(r);return r;
}
struct Param{long v[3];};
Mat step(Param p,int kind){
  const auto a=p.v[0],b=p.v[1],c=p.v[2];
  if(kind==0)return shift(a,b,c,0);
  if(kind==1){
    Mat s=shift(a,b,c,0),s2=prod(shift(a,b,c,1),s);
    return add(add(s2,s,6),id(),25);
  }
  Mat neg=add(shift(a,b,c+1,0),id(),-25);
  for(auto &r:neg.a)for(auto &w:r)w=-w;
  return inverse(neg);
}
Mat interval(Param p,int kind,int len){
  if(len==1)return step(p,kind);
  int h=len/2;
  auto left=interval(p,kind,h);p.v[kind]+=h;
  return prod(interval(p,kind,len-h),left);
}
int main(int argc,char**argv){
  if(argc<2){std::cerr<<"usage: contiguity full|tiny [number of blocks]\n";return 2;}
  bool full=std::string(argv[1])=="full";
  if(!full && std::string(argv[1])!="tiny")return 2;
  int steps[3]={full?1857:1,full?3714:2,full?5570:3};
  int last=argc>2?std::atoi(argv[2]):8;
  Param p{{0,0,0}}; Q R[3][2];
  // 5*y^j/(25-y): the residue column is -25^j/4.
  // y/(25-y)=25/(25-y)-1; polynomial term i*integral(-5) = 20.
  // y^2/(25-y)=625/(25-y)-25-y; i*integral(-5 y)=-20/3.
  R[0][0]=0;R[0][1]=Q(-1,4);R[1][0]=20;R[1][1]=Q(-25,4);
  R[2][0]=Q(1480,3);R[2][1]=Q(-625,4);
  for(int n=1;n<=last;n++){
    for(int s=0;s<3;s++){
      auto mat=interval(p,s,steps[s]);p.v[s]+=steps[s];
      Q out[3][2];
      for(int i=0;i<3;i++)for(int j=0;j<2;j++){
        for(int k=0;k<3;k++)out[i][j]+=mat.a[i][k]*R[k][j];
        out[i][j]/=mat.d;
      }
      for(int i=0;i<3;i++)for(int j=0;j<2;j++)R[i][j]=out[i][j];
    }
    for(int i=0;i<3;i++){
      std::cout<<n<<" "<<i;
      for(int j=0;j<2;j++)std::cout<<" "<<R[i][j].get_num().get_str(16)<<" "<<R[i][j].get_den().get_str(16);
      std::cout<<"\n";
    }
    std::cout<<std::flush;
  }
}
