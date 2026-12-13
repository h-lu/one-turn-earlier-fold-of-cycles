#pragma once
#include "model.hpp"
#include <array>

#ifdef REFINED
constexpr int degree = 14;
constexpr int mesh = 128;
#else
constexpr int degree = 12;
constexpr int mesh = 96;
#endif

// T is I for values and Jet<moving> for values with local derivatives.
template<typename T> using Coeff = std::array<T,degree+1>;
template<typename T> struct Increment { State<T> y; I dt; };
template<typename T>
T product(const Coeff<T>& a,const Coeff<T>& b,int k) {
    T x = a[0]*b[k];
    for (int j=1; j<=k; ++j) x = x+a[j]*b[k-j];
    return x;
}

// Polynomial case: sum coefficients 1,...,degree at the initial point.
// Remainder case: coefficient degree+1, with an arbitrary expansion
// point in the validated tube and arbitrary base time inside the cell.
template<bool moving,bool remainder,class T>
Increment<T> series(Arc s,State<T> y,T E) {
    constexpr int d = remainder ? degree+1 : degree;
    I A = remainder ? s.A_range() : s.A;
    I B = remainder ? s.B_range() : s.B;
    I da = s.da*s.h, db = s.db*s.h;
    Coeff<T> r,x,U,x2,f,g,C,D,M,dr,dw,K;
    Coeff<I> dt;
    T radius = y.r, second = y.w;
    Increment<T> ans{};
    T eps = scale_e*E;
    for (int k=0; k<d; ++k) {
        r[k] = radius;
        x[k] = A*radius;
        if (k) x[k] = x[k]+da*r[k-1];
        x2[k] = product(x,x,k);

        if constexpr (moving) {
            U[k] = -B*radius;
            if (k) U[k] = U[k]-db*r[k-1];
            T b = eps*second+(k ? I() : b0);
            f[k] = (k ? I() : 0.248_i)-0.78_i*x[k]-2.925_i*x2[k];
            g[k] = (k ? I() : 0.006_i)-0.195_i*x[k]-0.2_i*b;
            C[k] = (k ? I() : 0.1088_i)-0.352_i*x[k]-1.39_i*x2[k]
                   -0.975_i*product(x,x2,k)+product(f,U,k)+10*b+10*(eps*g[k]);
        } else {
            T c = y.w;
            U[k] = k==0 ? -B : (k==1 ? -db : I());
            f[k] = (k ? T() : c*(3.9_i-2.925_i*c)-I(1))
                   +(3.9_i-5.85_i*c)*x[k]-2.925_i*x2[k];
            K[k] = (k ? T() : c*(2.925_i*c-1.9_i))
                   +(2.925_i*c-0.95_i)*x[k]+0.975_i*x2[k];
            C[k] = -B*f[k]-A*K[k];
            if (k) C[k] = C[k]-db*f[k-1]-da*K[k-1];
        }

        D[k] = -A*C[k]-B*U[k];
        if (k) D[k] = D[k]-da*C[k-1]-db*U[k-1];
        M[k] = s.db*U[k]+s.da*C[k];

        // D*dr = h*r*M, D*dw = h*r*g (moving only).
        // D*dt = h*r (moving) or h (frozen).
        T R = s.h*product(r,M,k);
        T W{};
        if constexpr (moving) W = s.h*product(r,g,k);
        I time = s.h*(moving ? val(radius) : (k ? I() : I(1)));
        for (int i=1; i<=k; ++i) {
            R = R-D[i]*dr[k-i];
            if constexpr (moving) W = W-D[i]*dw[k-i];
            time = time-val(D[i])*dt[k-i];
        }
        dr[k] = R/D[0];
        radius = dr[k]/(k+1);
        if constexpr (moving) {
            dw[k] = W/D[0];
            second = dw[k]/(k+1);
        } else {
            second = T();
        }
        dt[k] = time/val(D[0]);
        if (!remainder || k==d-1) {
            ans.y = ans.y+State<T>{radius,second};
            ans.dt = ans.dt+dt[k]/(k+1);
        }
    }
    return ans;
}

template<bool moving>
State<Jet<moving>> tube(Arc s,State<Jet<moving>> start,Jet<moving> E,Tubes& stats) {
    // At a successful test the image start+[0,1]*field is strictly
    // interior. The iterations only choose a trial box.
    auto z = start;
    for (int k=0; k<18; ++k) {
        I D;
        auto test = start+sweep(field<moving>(s,z,E,D));
        if (inside(test,z)) {
            stats.add(z.r.v,D,z.w.v);
            return z;
        }
        z = inflate(test);
    }
    throw std::runtime_error("Picard inclusion failed");
}

// Track the central orbit with its own rounding enclosure. Recover the
// entire parameter box by the mean value theorem from the GLOBAL input.
// This keeps the changing phases of neighboring solutions correlated.
template<bool moving>
struct Track {
    using T = Jet<moving>;
    State<I> center;
    State<T> all;
    I time;
    const I par;
    const State<I> delta;

    // For moving arcs r,w at release are independent of E. Keep their
    // full initial rounding errors even in the central orbit.
    Track(State<I> initial,I parameter=I())
        : center(moving ? initial : State<I>{initial.r.mid(),initial.w.mid()}),
          par(parameter),
          delta(moving ? State<I>{par-par.mid(),I()} :
                State<I>{initial.r-center.r,initial.w-center.w}) {
        all.r = T(initial.r,moving ? I() : I(1));
        all.w = T(initial.w,I(),moving ? I() : I(1));
    }

    State<T> step(Arc s,Tubes& stats) {
        State<T> start{T(all.r.v,I(1)),T(all.w.v,I(),I(1))};
        T E(par,I(),I(),moving ? I(1) : I());
        auto box = tube<moving>(s,start,E,stats);
        auto tail = series<moving,true>(s,box,E);
        auto poly = series<moving,false>(s,start,E);
        auto map = start+poly.y+tail.y;
        time = time+(poly.dt+tail.dt);

        // The central input point and its error box are in the domain
        // of the local map. Bound their difference by the local Jacobian.
        State<I> mid{center.r.mid(),center.w.mid()};
        auto inc = series<moving,false>(s,mid,par.mid());
        State<I> err{center.r-mid.r,center.w-mid.w};
        center.r = mid.r+inc.y.r+tail.y.r.v+map.r.a*err.r+map.r.b*err.w;

        if constexpr (moving) {
            center.w = mid.w+inc.y.w+tail.y.w.v+map.w.a*err.r+map.w.b*err.w;
            I p = map.r.a*all.r.c+map.r.b*all.w.c+map.r.c;
            I q = map.w.a*all.r.c+map.w.b*all.w.c+map.w.c;
            all.r = T(center.r+p*delta.r,I(),I(),p);
            all.w = T(center.w+q*delta.r,I(),I(),q);
        } else {
            I p = map.r.a*all.r.a;
            I q = map.r.a*all.r.b+map.r.b;
            I c = map.r.a*all.r.c+map.r.c*(all.r.a*all.r.a);
            all.r = T(center.r+p*delta.r+q*delta.w,p,q,c);
        }
        return box;
    }
    void turn(int n,Tubes& stats,I cut=I()) {
        time = I();
        for (int q=0; q<4; ++q)
            for (int j=0; j<n; ++j)
                step(Arc(q,j,n,q==0 ? cut : I()),stats);
    }
};
