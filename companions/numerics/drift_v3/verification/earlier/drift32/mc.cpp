#include <cmath>
#include <vector>
#include <random>
#include <complex>
#include <fstream>
#include <iostream>
#include <iomanip>
#include <array>
#include <algorithm>
#include <stdexcept>
#include <thread>
using namespace std;
using Z=complex<double>;
constexpr int L=32;
struct Model {
 double h,a,x0,m0,inner,outer,cut;
 vector<double> c;
 Model(string name,double in, double out, double wmax):inner(in*in),outer(out*out),cut(wmax*wmax){
   ifstream indata(name);double r,s,q;
   indata>>r>>s;
   while(indata>>q) c.push_back(q);
   if(c.size()<10) throw runtime_error("coefficients missing");
   h=exp(-2*r/L);a=exp(-r);x0=a*exp(-s);m0=a*a/x0;
 }
 // v = X / x0. Invert u(t) = X in the slit-plane disk coordinate.
 // Outside the tested chart return an exterior sentinel for basin queries.
 Z T0(Z v) const{
    Z w=(1.-v)/(3.+.35*(v-1.));
    if (norm(w)>0.765*0.765) return Z(100.,0);
    for (int j=0;j<7;j++){
        Z f=c.back(),d=0;
        for(int k=int(c.size())-2;k>=0;--k) {
            d=d*w+f; f=f*w+c[k];
        }
        f-=v;
        if(norm(f)<4.e-30)break;
        if (j==6 || norm(w)>1.) return Z(100.,0);
        w-=f/d;
    }
    if(norm(w)>cut) return Z(100.,0);
    Z t=(4./h)*w/((1.-w)*(1.-w)+h*(1.+w)*(1.+w));
    for(int j=0;j<5;j++) t=t*t;
    return m0*t;
 }
 // Approximate the immediate basin in the power coordinate by forward
 // iteration into a trapping disk. Thresholds are numerical, not certified.
 bool inside(Z v) const{
    for(int i=0;i<90;i++){
      double u=norm(v);
      if (u<inner) return true;
      if (u>outer) return false;
      v=T0(v);
    }
    throw runtime_error("uncertain boundary");
 }
 // One call records a single return block: T0 costs two levels, and
 // every permitted rescaling by 1/a recovers one level.
 int step(Z& v) const{
    v=T0(v);
    if(!(norm(v)<outer))throw runtime_error("escaped basin");
    int j=0;
    while(inside(v/a)){
      v/=a;
      if(++j>500)throw runtime_error("extraordinary jump");
    }
    return j;
 }
};
#ifndef DRIFT_MODEL_ONLY
void part(const Model &m,int n,int pre,int size,int start,vector<array<long long,521>> &counts,int seed){
 for(int i=start;i<start+size;i++) {
    mt19937_64 gen(seed+i);
    uniform_real_distribution<double> ran(0.,1.);
    Z v;
    do{
       v=polar(exp(-6.5+8*ran(gen)),2*M_PI*ran(gen));
    }while( !m.inside(v) || m.inside(v/m.a) ||(i%2==0 ? abs(v)<0.6 : abs(v)>=0.6));
    auto& H=counts[i];  // r histogram and net displacements in four quarters
    for(int k=-pre;k<n;++k){
        int j=m.step(v);
        if(k>=0){
           ++H[j];
           H[501+k*4/n]+=j-2;
           if((k%64)==0 && (!m.inside(v)||m.inside(v/m.a)))throw runtime_error("bad orbit");
        }
    }
 }
}
int main(int argc,char**argv){
 if(argc!=11)return 1;
 Model m(argv[1],atof(argv[2]),atof(argv[3]),atof(argv[4]));
 int n=atoi(argv[5]),pre=atoi(argv[6]),threads=atoi(argv[7]),size=atoi(argv[8]),seed=atoi(argv[9]);
 vector<array<long long,521>> hist(threads*size);
 vector<thread> th;
 for(int j=0;j<threads;j++) th.emplace_back(part,cref(m),n,pre,size,j*size,ref(hist),seed);
 for(auto& t:th)t.join();
 ofstream out(argv[10]);long long cnt=0,s=0;double ss=0;
 for(auto& h:hist){long long sum=0;
    for(int j=0;j<=504;j++){
       out<<h[j]<<(j==504?"\n":" ");
       if(j<=500){sum+=h[j]*(j-2);cnt+=h[j];}
    }
    s+=sum;ss+=double(sum)*sum;
 }
 double drift=double(s)/cnt;
 cout<<setprecision(10)<<"steps "<<cnt<<"  drift "<<drift<<"  SE "<<sqrt((ss/hist.size()/n/n-drift*drift)/(hist.size()-1))<<endl;
 return 0;
}
#endif
