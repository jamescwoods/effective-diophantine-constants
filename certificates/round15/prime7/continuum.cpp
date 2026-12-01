#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <cstdlib>
#include <iostream>
#include <fstream>
#include <numeric>
using namespace std;using I=int64_t;using U128=__int128;using A=array<int,4>;
const I B=1<<18,Q=10000000; I margin=25000;
struct R{I l,r;};bool lt(R a,R b){return U128(a.l)*b.r<U128(b.l)*a.r;}
R mn(R a,R b){return lt(a,b)?a:b;}
I ceildiv(U128 a,U128 b){return (a+b-1)/b;}
I upper(A hi,I sumlo,int S){
 I mx=*max_element(hi.begin(),hi.end());if(sumlo<=B)return ceildiv(U128(Q)*mx,B);
 R left{B,mx};if(!lt(left,{S,1}))return ceildiv(Q,S);
 int ptr[4];I tot=0;for(int i=0;i<4;i++){ptr[i]=hi[i]/mx;tot+=ptr[i];}
 int k=left.l/left.r;I m=ceildiv(Q,S);
 while(lt(left,{S,1})){R end{min(S,k+1),1};
  for(int i=0;i<4;i++)if(hi[i])end=mn(end,{B*(ptr[i]+1),hi[i]});
  R cut=mn(end,{B*(tot-k),sumlo-B});
  if(lt(left,cut)){U128 num=U128(left.r)*cut.l-U128(left.l)*cut.r;m+=ceildiv(U128(Q)*num,U128(left.l)*cut.l);}
  if(end.l==(k+1)*end.r)k++;
  for(int i=0;i<4;i++)if(hi[i]&&B*(ptr[i]+1)*end.r==hi[i]*end.l){ptr[i]++;tot++;}
  left=end;
 }return m;
}
I v[45][5],lp[3];int cv[3][4],r[3];long long nodes=0,leaf=0;int maxdep=0,fatal=0;
bool test(A lo,A hi,int dep){
 nodes++;maxdep=max(maxdep,dep);
 if(nodes>5000000 || fatal)return false;
 I al=accumulate(lo.begin(),lo.end(),I(0)),ah=accumulate(hi.begin(),hi.end(),I(0));
 if(ah<B||al>10*B)return true;
 I cl=Q*max(B,al-B);
 for(int i=0;i<3;i++){I deficit=B*r[i];for(int j=0;j<4;j++)deficit-=cv[i][j]*hi[j];cl+=max(I(0),deficit)*lp[i];}
 I u=-1000000000000000000;
 for(int j=0;j<45;j++){I t=-B*v[j][4];for(int i=0;i<4;i++)t+=I(v[j][i]>=0 ?lo[i]:hi[i])*v[j][i];u=max(u,t);}
 I tol=u+cl,mass=ceildiv(U128(Q)*(*max_element(hi.begin(),hi.end())),B);
 if(tol>B*(mass+margin))return true;
 if(tol>margin*B && al>B) for(int S:{6,20,60,200,800}){
    mass=min(mass,upper(hi,al,S));if(tol>B*(mass+margin))return true;
    // Since this bound cannot improve upon 1/S, skip expensive levels near a wide box.
    if(dep<22 && S>=20)break;
 }
 int axis=0;for(int i=1;i<4;i++)if(hi[i]-lo[i]>hi[axis]-lo[axis])axis=i;
 if(hi[axis]-lo[axis]<=1){fatal=1;cerr<<"finest box fails:";for(int e:lo)cerr<<" "<<e;cerr<<" tol /BQ "<<double(tol)/B/Q<<" upper "<<double(mass)/Q<<"\n";return false;}
 int mid=(lo[axis]+hi[axis])/2;A LH=hi,RL=lo;LH[axis]=RL[axis]=mid;
 return test(lo,LH,dep+1)&&test(RL,hi,dep+1);
}
int main(int argc,char**argv){if(argc!=2 && argc!=3)return 2;if(argc==3)margin=atoi(argv[2]);int id=atoi(argv[1]);A es=id==21?A{21,24,27,28}:id==54?A{54,56,63,72}:id==56?A{56,63,72,84}:A{54,56,63,64};int p[]={2,3,7};
 for(int i=0;i<3;i++)for(int j=0;j<4;j++){int w=es[j],n=0;while(w%p[i]==0){n++;w/=p[i];}r[i]=max(r[i],cv[i][j]=n);}
 ifstream f("logs"+to_string(id)+".txt");for(I&x:lp)f>>x;for(auto&row:v)for(I&x:row)f>>x;if(!f)return 1;
 bool pass=test({0,0,0,0},{10*B,10*B,10*B,10*B},0);
 cout<<id<<" continuum positive buffer in ten-millionths "<<margin<<" pass "<<pass<<" visited boxes "<<nodes<<" max depths "<<maxdep<<"\n";return !pass;
}
