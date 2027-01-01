#include "principal.hpp"
int main(int argc,char**argv){
 if(argc!=4)return 1;
 Walk m("../p64.txt",.04,4.1,.68);
 mt19937_64 gen(284621);
 uniform_real_distribution<double> ran(0.,1.);
 long long all=0,blocks=0,d=0,d2=0,split=0,check=0;long long counts[502]={};
 int N=atoi(argv[1]),T=atoi(argv[2]);bool area=atoi(argv[3])!=0;
 for(int i=0;i<N;i++){
    Z u,v;
    do{
     auto radius=area? 4.1*m.a*pow(ran(gen),16):exp(-10.5+9.5*ran(gen));
     u=polar(radius,2*M_PI*ran(gen));
    }while(!m.ring(u));
    for(int k=0;k<(T>1?200:0);k++)m.jump(u);
    for(int k=0;k<T;k++){
      int off=m.inside(u/(m.a*m.a))?2:1;
      v=u/m.a;if(off==2)v/=m.a;
      if(!m.inside(v)||m.inside(v/m.a))throw runtime_error("not B ring");
      int net=m.step(v)-2;
      auto next=u;
      int s=m.jump(next); counts[s+1]++;d+=s;all++;
      if(off==2){
        if(s!=-1)throw runtime_error("first of pair must be -1");
        int s2=m.jump(next); counts[s2+1]++;d+=s2;all++;s+=s2;split++;
      }
      int off2=m.inside(next/(m.a*m.a))?2:1;
      if(s!=net+off-off2)throw runtime_error("offset error");
      if(abs(next/(off2==2?m.a*m.a:m.a)-v)>1.e-5)check++;
      blocks++;d2+=net;u=next;
    }
 }
 cout<<setprecision(10)<<"P steps "<<all<<" drift "<<double(d)/all<<" equiv B blocks "<<blocks<<" dB "<<double(d2)/blocks<<" p "<<double(split)/blocks<<" checks "<<check<<" sum offset "<<d-d2<<"\n";
 for(int j=0;j<12;j++)cout<<j-1<<"  "<<counts[j]<<"  "<<double(counts[j])/all<<"\n";
 return 0;
}
