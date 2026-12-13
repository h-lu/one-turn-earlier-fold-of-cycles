#pragma once
#include "flow.hpp"

// Errors between moving trajectories at equal angular coordinate.
// No differentiation of the function prescribing the extra input.
// For each step J.a,J.b differentiate in state, J.c in an independent
// scalar force rho with |rho| <= amplitude.
struct Comparison {
    using J = Jet<true>;
    I r,w;
    const I amplitude = 0.0003_i;
    Tubes tubes;
    Range trial_r,trial_w;

    static I endpoint(I old,I diagonal,I forcing) {
        // If a<1, exp(a)<=1/(1-a). Bound the inhomogeneous integral
        // over normalized time [0,1] by max(1,1/(1-a)).
        return upper(old/(I(1)-upper(diagonal))
                   + forcing/(I(1)-upper(sweep(diagonal))));
    }

    void step(Arc s,State<J> reference,I E) {
        I zr = 2*r+0.000000001_i, zw = 2*w+0.00003_i;
        State<J> y{J(reference.r.v+symmetric(zr),I(1)),
                   J(reference.w.v+symmetric(zw),I(),I(1))};
        J rho(symmetric(amplitude),I(),I(),I(1));
        I D;
        auto v = field<true>(s,y,J(E),D,rho);
        tubes.add(y.r.v,D,y.w.v);
        trial_r.add(zr);
        trial_w.add(zw);

        // First-contact test and a tighter bound throughout the cell.
        I er = r+magnitude(v.r.a)*zr+magnitude(v.r.b)*zw+magnitude(v.r.c)*amplitude;
        I ew = w+magnitude(v.w.a)*zr+magnitude(v.w.b)*zw+magnitude(v.w.c)*amplitude;
        require(er<zr && ew<zw,"feedback comparison box too small");

        r = endpoint(r,v.r.a,magnitude(v.r.b)*ew+magnitude(v.r.c)*amplitude);
        w = endpoint(w,v.w.b,magnitude(v.w.a)*er+magnitude(v.w.c)*amplitude);
    }
};
