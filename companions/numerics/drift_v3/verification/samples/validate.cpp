#define main sample_main
#include "walk.cpp"
#undef main
// Sample inverse images on a family of concentric circles, recover complex
// log radius and angle with the forward map. Uneven angular spacing near cuts.
int main(){
 for(int L:{32,64,128,256,512})for(string x:{"a","b"}){
   Walk m(L,x);double mx=0,mq=0;long n=0;
   for(double r:{4.5,1.,.07,.02,.003,1.e-6,1.e-55,1.e-195})for(int i=0;i<32*L;i++){
     double arg=(i+.5)*2*pi/(32*L);
     Z t=polar(exp(log(r/m.m)/L),arg);
     Z u=sqrt(1.+m.h*t),w=sqrt(1.-m.h*m.h*t);w=(u-w)/(u+w);
     Z v=0;for(int j=int(m.c.size())-1;j>=0;--j)v=v*w+m.c[j];
     Z y=m.lift(v);
     double dev=hypot(y.real()-log(r/m.m),remainder(y.imag()-L*arg,2*pi));
     mx=max(mx,dev);if(r>=.003)mq=max(mq,dev);
     if(!(dev<2.e-6)){cerr<<"error "<<L<<" "<<v<<" "<<y<<" "<<r<<" "<<dev<<endl;return 2;}
     n++;
   }
   cout<<L<<" "<<x<<" inverse/forward points "<<n<<" max deviation "<<mx<<" on r>=.003 "<<mq<<endl;
 }
}
