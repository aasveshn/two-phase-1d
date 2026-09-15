#pragma once

#include "StateW.h"
#include "../EOS/EOS.h"
#include "../Components/Components.h"

struct StateU {
    union {
        struct {
            double ar1, aru1, arE1, ar2, aru2, arE2;  
        };
        double v[6]; 
    };

    
    StateU() : ar1(0), aru1(0), arE1(0), ar2(0), aru2(0), arE2(0) {}

    
    StateU(double ar1, double aru1,  double arE1, 
           double ar2, double aru2,  double arE2)
        : ar1(ar1), aru1(aru1), arE1(arE1), ar2(ar2), aru2(aru2), arE2(arE2) {}

    StateU(const StateW& w, const Components& comp)
    {
        ar1 = w.a1*w.ro1;
        aru1 = w.a1*w.ro1*w.u1;
        arE1 = w.a1*w.ro1*E(e_P_ro(w.P1, w.ro1, comp.p1), w.u1);
        ar2 = (1-w.a1)*w.ro2;
        aru2 = (1-w.a1)*w.ro2*w.u2;
        arE2 =(1-w.a1)*w.ro2*E(e_P_ro(w.P2, w.ro2, comp.p2), w.u2);
    }

    inline void zero() {
        ar1 = aru1 = arE1 = ar2 = aru2 = arE2 = 0.0;
    }

    
    inline StateU operator+(const StateU& u) const {
        return StateU(
            ar1 + u.ar1, aru1 + u.aru1, arE1 + u.arE1,
            ar2 + u.ar2, aru2 + u.aru2, arE2 + u.arE2
        );
    }

    
    inline StateU operator-(const StateU& u) const {
        return StateU(
            ar1 - u.ar1, aru1 - u.aru1, arE1 - u.arE1,
            ar2 - u.ar2, aru2 - u.aru2, arE2 - u.arE2
        );
    }

    
    inline StateU operator*(double c) const {
        return StateU(
            ar1 * c, aru1 * c, arE1 * c,
            ar2 * c, aru2 * c, arE2 * c
        );
    }

    
    inline double operator[](int i) const { return v[i]; }
    inline double& operator[](int i) { return v[i]; }
};

inline StateU get_F_X(const StateU& U, const StateW& W, double a1, double a2) {
    StateU F;
    
    F[0] = U[1];                          
    F[1] = U[1] * W.u1 + a1 * W.P1;                        
    F[2] = (U[2] + a1 * W.P1) * W.u1;     

    F[3] = U[4];                         
    F[4] = U[4] * W.u2 + a2 * W.P2;                        
    F[5] = (U[5] + a2 * W.P2) * W.u2;     

    return F;
}
