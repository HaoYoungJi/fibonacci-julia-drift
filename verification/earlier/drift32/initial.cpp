// Compare the stationary drift estimate with a one-block area sample on S.
#define DRIFT_MODEL_ONLY
#include "mc.cpp"
int main() {
    Model m("p64.txt",.04,4.1,.68);
    mt19937_64 gen(1781761);
    uniform_real_distribution<double> ran(0.,1.);
    double u=0,u2=0;int count=0;
    constexpr int n=1000000;
    while(count<n) {
        // v = (alpha^2*s)^32/x0.  Area ds projects to
        // C*|v|^(2/32-2) dA(v), so |v|^(2/32) is uniform.
        double r=4.1*pow(ran(gen),16);
        Z v=polar(r,2*M_PI*ran(gen));
        if(!m.inside(v)||m.inside(v/m.a))continue;
        int j=m.step(v)-2;
        u+=j;u2+=j*j;++count;
    }
    cout<<"One step from normalized area on S: "<<u/n
        <<"   SE "<<sqrt((u2/n-u/n*u/n)/(n-1))<<endl;
}
