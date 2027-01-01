#include "principal.hpp"
int main(int argc,char**argv){
 if(argc!=5)return 1;
 Walk m("../p64.txt",.04,4.1,.68);
 mt19937_64 gen(731013);
 uniform_real_distribution<double> ran(0.,1.);
 int N=atoi(argv[1]),burn=atoi(argv[2]),T=atoi(argv[3]);int mode=atoi(argv[4]);
 long long sum=0,nn=0; double ss=0;int hi=0;
 vector<long long> accum(T),pos(T),neg(T),tail(T);
 for(int i=0;i<N;i++){
    Z u;
    do{
      auto radius=4.1*m.a*pow(ran(gen),16);
      u=polar(radius,2*M_PI*ran(gen));
    }while(!m.ring(u));
    if(mode==1&&!m.K(m.T0(u/m.a)/m.a)){i--;continue;}
    for(int k=0;k<burn;k++)m.jump(u);
    long long s=0;
    for(int k=0;k<T;k++){
      int j=m.jump(u);sum+=j;nn++;s+=j;
      if(j==-1)neg[k]++;if(j>0)pos[k]++;
      if(j>=10)tail[k]+=j-9;
      accum[k]+=j;hi=max(j,hi);
    }
    ss+=double(s)*s;
 }
 double d=double(sum)/nn;
 cout<<setprecision(10)<<"N "<<N<<" burn "<<burn<<" T "<<T<<" mode "<<mode<<" mean "<<d<<" SE "<<sqrt((ss/N/T/T-d*d)/(N-1))<<" max "<<hi<<endl;
 for(int k=0;k<min(T,15);k++) cout<<k+1<<" "<<double(accum[k])/N<<" "<<double(neg[k])/N<<" "<<double(pos[k])/N<<" "<<double(tail[k])/N<<endl;
}
