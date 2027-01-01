#include "principal.hpp"
int main(int argc,char**argv){
 if(argc!=5 && argc!=6)return 1;
 bool low=argc==6 && string(argv[5])=="48";
 Walk m=low ? Walk("../p48.txt",.045,3.95,.70) : Walk("../p64.txt",.04,4.1,.68);
 mt19937_64 gen(731013);
 uniform_real_distribution<double> ran(0.,1.);
 int N=atoi(argv[1]),burn=atoi(argv[2]),T=atoi(argv[3]);int mode=atoi(argv[4]);if ((mode!=1 && mode!=2)||N<2||T<1||burn<0) return 1;
 long long sum=0,nn=0; double ss=0;int hi=0;
 long long down=0,flat=0,up=0,usum=0;
 vector<long long> accum(T),pos(T),neg(T),tail(T);
 for(int i=0;i<N;i++){
    Z u;
    do{
      // even power identifies the two signs. Sample by length (1) or area (2).
      auto radius=(low?3.95:4.1)*m.a*pow(ran(gen),32/mode);
      u=mode==1 ? Z(radius,0.) : polar(radius,2*M_PI*ran(gen));
    }while(!m.ring(u));

    for(int k=0;k<burn;k++)m.jump(u);
    long long s=0;
    for(int k=0;k<T;k++){
      int j=m.jump(u);sum+=j;nn++;s+=j;
      if(j==-1){neg[k]++;down++;}else if(j>0){pos[k]++;up++;usum+=j;}else flat++;
      if(j>=10)tail[k]+=j-9;
      accum[k]+=j;hi=max(j,hi);
    }
    ss+=double(s)*s;
 }
 if(down+flat+up!=nn || usum-down!=sum)throw runtime_error("totals");
 double d=double(sum)/nn;
 cout<<setprecision(10)<<"N "<<N<<" burn "<<burn<<" T "<<T<<" mode "<<mode<<" mean "<<d<<" SE "<<sqrt((ss/N/T/T-d*d)/(N-1))<<" max "<<hi<<endl;
 cout<<"down "<<down<<" flat "<<flat<<" up "<<up<<" sum of positive jumps "<<usum<<endl;
 for(int k=0;k<min(T,15);k++) cout<<k+1<<" "<<double(accum[k])/N<<" "<<double(neg[k])/N<<" "<<double(pos[k])/N<<" "<<double(tail[k])/N<<endl;
}
