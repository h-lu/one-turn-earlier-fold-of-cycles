#pragma once
#include "interval.hpp"

// Derivatives for a single angular step. The independent variables are
// the LOCAL inputs. Chain rules between steps are in flow.hpp.
//
// Moving: value, d/dr, d/dw, d/dE. Frozen: value, d/dr, d/dc, half d^2/dr^2.
// Here c is the equilibrium voltage, and E is 10^6 times the slow rate.
// In the feedback comparison the last moving slot is used for d/d rho.
template<bool moving>
struct Jet {
    I v,a,b,c;
    Jet(I value=I(), I radial=I(), I second=I(), I extra=I())
        : v(value), a(radial), b(second), c(extra) {}

    friend Jet operator+(Jet x,Jet y) { return {x.v+y.v,x.a+y.a,x.b+y.b,x.c+y.c}; }
    friend Jet operator-(Jet x,Jet y) { return {x.v-y.v,x.a-y.a,x.b-y.b,x.c-y.c}; }
    friend Jet operator-(Jet x) { return {-x.v,-x.a,-x.b,-x.c}; }
    friend Jet operator*(I k,Jet x) { return {k*x.v,k*x.a,k*x.b,k*x.c}; }
    friend Jet operator*(int k,Jet x) { return {k*x.v,k*x.a,k*x.b,k*x.c}; }
    friend Jet operator/(Jet x,int k) { return {x.v/k,x.a/k,x.b/k,x.c/k}; }

    friend Jet operator*(Jet x,Jet y) {
        I c = x.v*y.c + x.c*y.v;
        if constexpr (!moving) c = c + x.a*y.a;
        return {x.v*y.v, x.a*y.v+x.v*y.a, x.b*y.v+x.v*y.b, c};
    }
    friend Jet operator/(Jet x,Jet y) {
        // Solve y*z=x, first for z.v, next for z.a, finally for z.c.
        I v = x.v/y.v;
        I a = (x.a-y.a*v)/y.v;
        I c = x.c-v*y.c;
        if constexpr (!moving) c = c-a*y.a;
        return {v,a,(x.b-y.b*v)/y.v,c/y.v};
    }
    friend Jet inflate(Jet x) {
        return {inflate(x.v),inflate(x.a),inflate(x.b),inflate(x.c)};
    }
    friend Jet sweep(Jet x) {
        return {sweep(x.v),sweep(x.a),sweep(x.b),sweep(x.c)};
    }
    friend bool inside(Jet x,Jet y) {
        return inside(x.v,y.v) && inside(x.a,y.a)
            && inside(x.b,y.b) && inside(x.c,y.c);
    }
};
inline I val(I x) { return x; }
template<bool m> inline I val(Jet<m> x) { return x.v; }
