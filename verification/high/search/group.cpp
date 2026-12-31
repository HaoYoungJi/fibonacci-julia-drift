// Finite upper bounds on the inverse transfer operator. Use -ffp-contract=off.
#include <algorithm>
#include <array>
#include <cmath>
#include <complex>
#include <cstdio>
#include <cstdlib>
#include <vector>
#include <map>
#include <unordered_map>
#include <cstdint>
#include <cassert>
#include <fstream>
#include <string>
#include <limits>
#ifdef NDEBUG
#error enable assertions
#endif
using namespace std;
using Z=complex<double>;
constexpr double pi=3.141592653589793;
double rho,s,h,c[151];
constexpr int L=DEG, J=L;
double theta=3.2/L;
double ktail=L==64?.0026:.00105;
int M=32;
struct Cell {int x,y,l,p;};
vector<Cell> cells;
unordered_map<long long,int> layer[2][8];
int nx[8],ny[8];
int id(int x,int y,int l,int p){
  long long u=x+12*(M<<l);
  if(u<0||u>=nx[l]||y<0||y>=ny[l]){
    fprintf(stderr,"outside: %d %d l%d p%d\n",x,y,l,p);abort();}
  int &k=layer[p][l].try_emplace(u*ny[l]+y,-1).first->second;
  if(k==-1){k=cells.size();cells.push_back({x,y,l,p});}
  return k;
}
struct Box{double x,y,r;};
Box center(Cell a){
  double d=1./(M<<a.l);
  return {(a.x+.5)*d,(a.y+.5)*d,d*.707107};
}
struct Set {vector<int> b;
 void visit(double x0,double x1,double y0,double y1,int x,int y,int l,int p){
   double d=1./(M<<l);
   double X=(x+.5)*d,Y=(y+.5)*d;
   double d0=abs(X-(s-rho)),d1=p?100:abs(X-s);
   if(l<7 && max(Y,min(d0,d1)) < ldexp(0.84,-l)){
     for(int i=2*x;i<=2*x+1;i++)for(int j=2*y;j<=2*y+1;j++){
       if((i+1)*d*.5>=x0&&i*d*.5<=x1&&(j+1)*d*.5>=y0&&j*d*.5<=y1)
         visit(x0,x1,y0,y1,i,j,l+1,p);
     }
   }else b.push_back(id(x,y,l,p));
 }
 void add(double x0,double x1,double y0,double y1,int p){
   x0-=1e-9;x1+=1e-9;y0=max(0.,y0-1e-9);y1=min(pi+1e-9,y1+1e-9);
   assert(x0>-12&&x1<2&&y0<=y1);
   for(int i=floor(x0*M);i<=int(floor(x1*M));i++)
   for(int j=floor(y0*M);j<=int(floor(y1*M));j++)
     visit(x0,x1,y0,y1,i,j,0,p);
 }
};
struct Edge {float d; int off,n;};
struct Row {int off,n; int extra=-1;};
#include <deque>
deque<Edge> edges;
deque<int> targets;
vector<Row> rows;
double weight[J],boundw=0,ming=1,mint=1;
Z root32[J][L];
double branch(Box a,int j,int k,Set &out){
  Z t=root32[j][k]*exp(Z(a.x,a.y)/double(L));
  Z A=1.+h*t,B=1.-h*h*t;
  double T=abs(t),ra=T*a.r/L*(1+a.r/L)+1e-11;
  double aa=abs(A),bb=abs(B);
  assert(A.real()>.01&&B.real()>.01&&T<1.16&&T>.008);
  Z u=sqrt(A),v=sqrt(B),w=(u-v)/(u+v);
  double W=abs(w),ab=aa*bb;
  // preliminary and refined bounds for variation of phi
  double factor=h*(1+h)*ra/(4*(aa-h*ra)*(bb-h*h*ra));
  double dw=2.*factor+1e-10;
  if(!(W+dw<.82)){fprintf(stderr,"disk: %.9g %.9g %d %d %.6g %.6g\n",a.x,a.y,j,k,W,dw);abort();}
  dw=(abs(1.-w*w)+dw*(2*W+dw))*factor+1e-10;
  boundw=max(boundw,W+dw);
  int m=W<.12?14:W<.2?17:W<.3?22:W<.45?33:W<.6?51:W<.7?73:W<.75?95:145;
  Z g=c[m],d=0.;
  for(int i=m-1;i>=0;--i){d=d*w+g;g=g*w+c[i];}
  double G=abs(g),D=abs(d);
  ming=min(G,ming);mint=min(T,mint);
  assert(G>1e-6&&D>.001&&G<6&&D<12);
  double d2=W+dw<.3?5.:W+dw<.45?8.:W+dw<.6?14.:W+dw<.7?23.:W+dw<.75?31.:55.;
  double dd=d2*dw+3.e-10;
  double dg=(D+.5*dd)*dw+3.e-10;
  if(!(dg<G*.5)){fprintf(stderr,"large: %.9g %.9g %d %d %.6g %.6g\n",a.x,a.y,j,k,G,dg);abort();}
  double w1=abs(1.-w*w)+dw*(2*W+dw);
  double jac=(D+dd)/(G-dg)*w1*(T+ra)*h*(1+h)/((4*L)*(aa-h*ra)*(bb-h*h*ra));
  Z L=log(g);
  double rad=a.r*jac*1.000004+4.e-10/G;
  out.add(L.real()-rad,L.real()+rad,abs(L.imag())-rad,abs(L.imag())+rad,j>=2);
  return jac*jac*weight[j]*1.000004;
}
void append(double d,Set &out){
 assert(!out.b.empty());
 edges.push_back({float(d),int(targets.size()),int(out.b.size())});
 targets.insert(targets.end(),out.b.begin(),out.b.end());
}
map<pair<int,int>,int> refidx;
vector<Row> remote;
double farSize=8;
bool near_(int j,int k){
   int u=(k+L/4)%(L/2)-L/4;
   return (j<=4&&abs(u)<=3)||(j<=10&&abs(u)<=1);
}
Row part(Box a,int p,bool inner){

  if(a.x+a.r>=1.65){fprintf(stderr,"x>1.6: %g %g\n",a.x,a.y);abort();}
  Row R{int(edges.size()),0};
  Set out; static vector<double> sums(2000000); vector<int> touched;
  for(int j=0;j<J;j++)for(int k=0;k<L;k++){
    if(j==1&&p&&k==0)continue; if(near_(j,k)!=inner)continue;
    out.b.clear();
    double d=branch(a,j,k,out);
    if(out.b.size()>1)append(d,out);
    else {int i=out.b[0]; assert(i>=0&&i<(int)sums.size()); if(sums[i]==0)touched.push_back(i);sums[i]+=d;}
  }
  for(int i:touched){out.b.clear();out.b.push_back(i);append(sums[i],out);sums[i]=0;}
  R.n=edges.size()-R.off;
  return R;
}
void make(Cell cell){
  Box a=center(cell);
  int width=(M<<cell.l);
  int f=int(farSize);
  int X=int(floor(a.x*f)),Y=int(floor(a.y*f));
  assert(width%f==0);
  auto key=make_pair(X,Y);
  if(!refidx.count(key)){
    refidx[key]=int(remote.size());
    remote.push_back(part({(X+.5)/f,(Y+.5)/f,.707107/f},0,false));
  }
  Row r=part(a,cell.p,true);
  r.extra=refidx[key];
  rows.push_back(r);
}
double val(const Edge &e,const vector<double>&a){
  double m=0;
  for(int t=e.off;t<e.off+e.n;t++)m=max(m,a[targets[t]]);
  return m*e.d;
}
double upper_ratio(const vector<double>&a, vector<double>&b){
  double lo=1e10,hi=0; int imax=0;
  double tail=val(edges[0],a);
  vector<double> Rval;
  for (auto r:remote){
    double d=0;
    for(int t=r.off;t<r.off+r.n;t++)d+=val(edges[t],a);
    Rval.push_back(d);
  }
  for(size_t i=0;i<rows.size();i++){
    Row r=rows[i]; double d=tail+Rval[r.extra];
    for(int j=r.off;j<r.off+r.n;j++)d+=val(edges[j],a);
    b[i]=d;
    lo=min(lo,d/a[i]);
    if(hi<d/a[i]){hi=d/a[i];imax=i;}
  }
  auto f=center(cells[imax]);
  printf("min %.8f max %.8f x %.4g y %.4g p%d min(h) %.5g max(h) %.5g\n",lo,hi,f.x,f.y,cells[imax].p,*min_element(a.begin(),a.end()),*max_element(a.begin(),a.end()));
  return hi;
}
int main(int argc,char**argv){
  ifstream f("enclosure.txt");f>>rho>>s>>h;for(double &d:c)f>>d;assert(f);
  if(argc>1)M=atoi(argv[1]); if(argc>2)farSize=atoi(argv[2]);
  for(int j=0;j<J;j++){
    weight[j]=exp(theta*(j-2));
    for(int k=0;k<L;k++)root32[j][k]=exp(Z(-s-(j-1)*rho,2*pi*k)/double(L));
  }
  for(int l=0;l<=7;l++){
    nx[l]=15*(M<<l)+4;ny[l]=4*(M<<l)+4;
  }
  Set E;E.add(-.040,.040,0,.040,1);append(ktail,E);
  for(size_t i=0;i<cells.size();i++){
    if(i%5000==0)fprintf(stderr,"%zu / %zu ; %zu edges\n",i,cells.size(),edges.size());
    make(cells[i]);
  }
  printf("M=%d cells=%zu edges=%zu targets=%zu maxw %.6g ming %.6g mint %.6g\n",M,cells.size(),edges.size(),targets.size(),boundw,ming,mint);
  vector<double> a(cells.size(),1.),b=a;
  for(size_t i=0;i<cells.size();i++){
    auto q=center(cells[i]);Z z(q.x,q.y);
    a[i]+=1./norm(z-s+rho)+1.2*(1-cells[i].p)/norm(z-s);
  }
  double hi_prev=10; for(int it=0;it<150;it++){
    printf("%d ",it);double q=upper_ratio(a,b);fflush(stdout);
    if(it>=12&&q<.9985)break;hi_prev=q;
    double scale=1/b[0];
    for(auto &x:b)x*=scale;
    b.swap(a);
  }
  ofstream save("candidate"+to_string(M)+".txt");
  for(size_t k=0;k<cells.size();k++){
    auto i=cells[k];save<<i.x<<" "<<i.y<<" "<<i.l<<" "<<i.p<<" "<<llround(1.e10*a[k])<<"\n";
  }
}
