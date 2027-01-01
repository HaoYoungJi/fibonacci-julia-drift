#pragma once
#define DRIFT_MODEL_ONLY
#include "../mc.cpp"
// Variable v=(alpha^2*y)^32 / x0.  q(u)=G(u/alpha).
struct Walk:Model {
 using Model::Model;
 // x belongs to K(q) if it stays in alpha*B. Stop on entering
 // alpha^2*B, which is in the attracting 2-cycle of basins.
 bool K(Z u) const{
    for (int i=0;i<200;i++){
        Z y=u/a;
        if (!inside(y))return false;
        if (inside(y/a))return true;
        u=T0(y);
    }
    throw runtime_error("K timeout");
 }
 bool ring(Z u) const{return K(u)&&!K(u/a);}
 int jump(Z& u)const{
   u=T0(u/a);
   int j=0;
   while(K(u/a)){u/=a;if(++j>400)throw runtime_error("depth");}
   return j-1;
 }
};
