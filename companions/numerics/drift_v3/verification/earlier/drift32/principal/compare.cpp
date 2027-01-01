#include <cmath>
#include <vector>
#include <array>
#include <complex>
#include <random>
#include <fstream>
#include <iostream>
#include <iomanip>
using namespace std;
using C=complex<double>;
struct Pair{double v,b;};
const int L=32, maxn=24;
const double t=1.99841449900786607031, tang=tan(M_PI/L);
array<int,maxn+1> S;
vector<Pair> orbit;
double R=0.9082174303010669;
void init(){
 S[0]=1;S[1]=2;
 for(int i=2;i<=maxn;i++)S[i]=S[i-2]+S[i-1];
 orbit.resize(S[maxn]+1);
 ifstream f("orbit.bin",ios::binary);
 f.read((char*)orbit.data(),orbit.size()*sizeof(Pair));
 if(!f)throw runtime_error("orbit file");
}
// d_i=H^i(0), w_i = H^i(z)/d_i-1. Require the 32nd-root sector
// containing d_i at each intermediate time. Avoid subtracting
// near-equal critical orbit values in ordinary double precision.
bool member(C z, int n);long long early=0,tests=0;
bool central(C z, int n, C &out,bool test=false){
 C w=z;
 for(int i=0;i<5;i++)w=w*w;
 w*=-t;
 for(int i=1;i<S[n];i++){
    if(!(abs(w.imag())<tang*(1.+w.real())))return false;
    if(test){
        C v=(1.+w)*orbit[i].v;
        tests++;
        if(member(v,n-1)) throw runtime_error("earlier hit");
    }
    for(int k=0;k<5;k++)w=w*(w+2.);
    w*=orbit[i+1].b;
 }
 out=orbit[S[n]].v*(1.+w);return isfinite(out.real())&&isfinite(out.imag());
}
bool member(C z,int n){
 for(int k=n;k>=2;--k){
    if(abs(z)>R || !central(z,k,z))return false;
 }
 return abs(z)<R;
}
// Check membership in the central pullbacks, not just the radius.
// Record the difference of measured depths with no fixed jump cost.
int depth(C z,int n,int top){
 if(!member(z,n))throw runtime_error("bad lower level");
 while(n<top && member(z,n+1))++n;
 return n;
}
int main(int argc,char**argv){
 if(argc<6) return 1;
 init();
 int n0=atoi(argv[1]),nmin=atoi(argv[2]),top=atoi(argv[3]),N=atoi(argv[4]),steps=atoi(argv[5]);
 if(argc>=7)R=atof(argv[6]);
 if(nmin<2||nmin>n0||n0>=top||top>maxn||steps<1||N<1) return 1;
 bool firstcheck=argc>=10 && atoi(argv[9]);
 mt19937_64 gen(13030+n0);
 double window=argc>=8?atof(argv[7]):1.3;
 bool use_full=window==0.;
 uniform_real_distribution<double> rnd(0,1);
 int attempts=0,bottom=0,upper=0,ok=0;
 vector<long long> all_disp(steps), survived(steps), survivor_disp(steps), reached(steps), active(steps), active_disp(steps);
 vector<array<long long,50>> h(steps);
 double scale=abs(orbit[S[n0]].v);
 // Sample planar area, or length on the real axis with REAL_STARTS.
 double rad=use_full?R:window*scale;
 long long delta=0,length=0;
 double sq=0.,lt=0.,cross=0.;
 double maxr=0;
 vector<long long> exits(3), duration(3);
 ofstream example;
 if(argc>=9){example.open(argv[8]); example<<setprecision(17);}
 for(int k=0;k<N;k++){
    C z;
    do{++attempts;
#ifdef REAL_STARTS
       z=C(rad*(2*rnd(gen)-1),0.);
#else
       z=polar(rad*sqrt(rnd(gen)),2*M_PI*rnd(gen));
#endif
    }
    while(!member(z,n0)||member(z,n0+1));
    maxr=max(maxr,abs(z)/scale);
    int n=n0,used=0;
    if(example.is_open())example<<z.real()<<" "<<z.imag()<<" "<<n;
    for(int it=0;it<steps;it++){
       if(!central(z,n,z,firstcheck))throw runtime_error("return failed");
       int newn=depth(z,n-1,top);
       ++h[it][newn-n+10];n=newn;
       if(example.is_open()) example<<" "<<n;
       used++;
       int last=(n==top||n<nmin)?steps:it+1;
       for(int ix=it;ix<last;ix++){
           all_disp[ix]+=n-n0;
           if(n>=nmin){survived[ix]++;survivor_disp[ix]+=n-n0;}
           if(n==top)reached[ix]++;
           if(n>=nmin && n<top){active[ix]++;active_disp[ix]+=n-n0;}
       }
       if(n==top){upper++;break;}
       if(n<nmin){bottom++;break;}
       if(it==steps-1)++ok;
    }
    if(example.is_open())example<<"\n";
    int status=n==top?2:(n<nmin?0:1);
    int dx=n-n0;
    delta+=dx;length+=used;sq+=dx*dx;cross+=dx*used;lt+=used*used;
    exits[status]+=dx;duration[status]+=used;
 }
 double drift=double(delta)/length;
 double se=sqrt((sq-2*drift*cross+drift*drift*lt)*N/(N-1))/length;
 cout<<setprecision(9)<<"steps "<<length<<" sum "<<delta<<" drift "<<drift<<" trajectory SE "<<se<<" proposal radius "<<rad<<" by exit (net,steps) ";
 for(int l=0;l<3;l++)cout<<exits[l]<<","<<duration[l]<<" ";
 cout<<endl;
 cout<<setprecision(10)<<"start "<<n0<<" lower "<<nmin<<" cap "<<top<<" R "<<R<<" samples "<<N<<" proposals "<<attempts<<" maxr "<<maxr<<" bottom "<<bottom<<" cap "<<upper<<" live "<<ok<<endl;
 long long tot=0,net=0;
 int i=0;
 for(auto& hh:h){
    long long den=0,num=0;
    for(int j=0;j<50;j++){num+=(j-10)*hh[j];den+=hh[j];}
    tot+=den;net+=num;
    cout<<++i<<" "<<den<<" "<<num<<" "<<double(num)/max(1LL,den)<<" "<<double(net)/tot<<"  hist ";
    for(int j=9;j<=top-nmin+10;j++)cout<<hh[j]<<" ";
    cout<<endl;
 }
 cout<<"horizon  mean_stopped_displacement  no_lower_count  no_lower_mean  reached_cap  still_active  active_mean"<<endl;
 for(int j=0;j<steps;j++) {
     cout<<j+1<<" "<<double(all_disp[j])/N<<" "<<survived[j]<<" "<<double(survivor_disp[j])/max(1LL,survived[j])<<" "<<reached[j]<<" "<<active[j]<<" "<<double(active_disp[j])/max(1LL,active[j])<<endl;
 }
 if(all_disp.back()!=net)throw runtime_error("endpoint sum");
 if(firstcheck) cout<<"early hits "<<early<<" checks "<<tests<<endl;
 if(tot!=length||net!=delta||bottom+upper+ok!=N)throw runtime_error("check totals");
}
