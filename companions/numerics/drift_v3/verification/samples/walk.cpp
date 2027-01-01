#include <cmath>
#include <vector>
#include <complex>
#include <random>
#include <array>
#include <fstream>
#include <iostream>
#include <iomanip>
#include <thread>
#include <algorithm>
#include <chrono>
#include <atomic>
#include <stdexcept>
using namespace std;
using Z=complex<double>;
using Count=long long;
static const double pi=acos(-1.);
static constexpr int Rmax=8192;
struct Walk {
 int L; double rho,s,h,a,m,rcut,inner,outer,neartrap;
 vector<double> c; double gc[55];vector<Z> start;
 Walk(int l,string variant):L(l){
    string f=to_string(l)+"_"+variant;
    ifstream in("p"+f+".txt");in>>rho>>s;
    double y;while(in>>y)c.push_back(y);
    ifstream fast("fast"+f+".txt");fast>>rcut;for(auto& t:gc)fast>>t;
    ifstream grid("start"+f+".bin",ios::binary);start.resize(446*150);grid.read((char*)start.data(),start.size()*sizeof(Z));
    if(!grid||!fast||c.size()<80)throw runtime_error("inputs");
    h=exp(-2*rho/l);a=exp(-rho);m=a*exp(s);
    outer=variant=="a"?4.15:4.4;inner=(variant=="a"?.68:.34)*a;
    neartrap=(variant=="a"?.35:.23)*a;
 }
 // log(T0(v)/m); sentinel for failed extrapolation in a basin query.
 Z lift(Z v)const{
    double n=norm(v);
    if(n<.206*.206){
        Z u=v/.44;int p=n<.045*.045?16:(n<.1*.1?24:50);
        Z y=gc[p];for(int j=p-1;j>=0;j--)y=y*u+gc[j];
        return y;
    }
    int i=int(round(real(v)*100))+25,j=int(round(abs(imag(v))*100));
    if(i<0||i>=446||j>=150)return Z(100,0);
    Z w=start[i*150+j];if(imag(v)<0)w=conj(w);
    for(int b=0;b<14;b++){
        double W=norm(w);
        if(!(W<(rcut+.016)*(rcut+.016)))return Z(100,0);
        int N=min(int(c.size())-1,W<.04?24:W<.16?41:W<.3025?64:W<.4225?89:W<.5625?132:W<.6724?191:W<.7396?260:382);
        Z y=c[N],d=0;
        for(int k=N-1;k>=0;k--){d=d*w+y;y=y*w+c[k];}
        y-=v;
        if(norm(y)<2e-29)break;
        if(b==13)return Z(100,0);
        w-=y/d;
    }
    Z t=(4./h)*w/((1.-w)*(1.-w)+h*(1.+w)*(1.+w));
    return double(L)*log(t);
 }
 bool inside(Z v)const{
    for(int i=0;i<3000;++i){
       double n=norm(v); if(n<inner*inner||norm(v-a)<neartrap*neartrap)return true;
       if(n>outer*outer)return false;
       Z y=lift(v);
       if(real(y)<-8)return true;
       if(real(y)>6)return false;
       v=m*exp(y);
    }
    cerr<<"boundary "<<L<<" "<<v<<endl;throw runtime_error("boundary");
 }
 int step(Z& v) const {
    auto y=lift(v);
    if(!(y.real()<log(outer/m))||!isfinite(y.imag())){cerr<<"orbit escape "<<L<<" "<<v<<" "<<y<<endl;throw runtime_error("exit");}
    int j=max(0,int(floor((log(inner/m)-y.real())/rho)));
    v=m*exp(y+rho*j);
    while(inside(v/a)){
       v/=a;++j;
       if(j>=Rmax)throw runtime_error("big jump");
    }
    return j;
 }
};
struct Stats {array<int,Rmax> histogram{};array<Count,4> parts{};};
void part(const Walk &m,int n,int pre,int idx,int nt,vector<Stats>&counts,int seed){
 for(int i=idx;i<counts.size();i+=nt){
    mt19937_64 gen(seed+i);
    uniform_real_distribution<double> ran(0.,1.); Z v;
    do{double r=exp(-8.8+10.2*ran(gen));v=polar(r,2*pi*ran(gen));}
    while(!m.inside(v)||m.inside(v/m.a)||(i%2==0?abs(v)<.6:abs(v)>=.6));
    auto &H=counts[i];
    for(int k=-pre;k<n;++k){
       int j=m.step(v);
       if(j>=Rmax)throw runtime_error("histogram size");
       if(k>=0){++H.histogram[j];H.parts[4*k/n]+=j-2;}
       if(k%128==0&&(!m.inside(v)||m.inside(v/m.a)))throw runtime_error("bad orbit");
    }
 }
}
int main(int argc,char**argv){
 if(argc!=9)return 1;
 auto before=chrono::steady_clock::now();
 Walk m(atoi(argv[1]),argv[2]);
 int n=atoi(argv[3]),pre=atoi(argv[4]),nt=atoi(argv[5]),num=atoi(argv[6]),seed=atoi(argv[7]);
 vector<Stats> hist(num);vector<thread> th;
 for(int j=0;j<nt;j++)th.emplace_back(part,cref(m),n,pre,j,nt,ref(hist),seed);
 for(auto &t:th)t.join();
 ofstream out(argv[8]);Count tot=0;double ss=0;int mx=0;
 for(auto& h:hist){
    Count dd=0;
    for(auto q:h.parts){out<<q<<" ";dd+=q;}
    for(int j=0;j<Rmax;j++)if(h.histogram[j]){out<<j<<":"<<h.histogram[j]<<" ";mx=max(mx,j);}
    out<<"\n";tot+=dd;ss+=double(dd)*dd;
 }
 double drift=double(tot)/num/n;
 cout<<setprecision(9)<<m.L<<" "<<argv[2]<<" blocks "<<(Count(n)*num)<<" drift "<<drift<<" se "<<sqrt((ss/num/n/n-drift*drift)/(num-1))<<" scaled "<<drift*log(m.L)<<" maxjump "<<mx<<" seconds "<<chrono::duration<double>(chrono::steady_clock::now()-before).count()<<endl;
 return 0;
}
