#pragma once
#include "jet.hpp"

// All parameters are in the original time units. We write b=-z.
inline const I X0 = 1.2956341805349536_i;
inline const I Y0 = 1.173427335243638_i;
inline const I b0 = 0.0020590931030609115_i;
inline const I gate = 1.295492756559226_i;
inline const I scale_e = 0.000001_i;
inline const I center_moving = 0.8_i;
inline const I b_ref = 0.002064092985_i;
inline const I X_ref = 1.289344383744_i;
inline const I b_box = b_ref + symmetric(0.000000501_i);
inline const I b_bracket = b_ref + symmetric(0.0000000000002_i);

inline I initial_speed() {
    return X0*X0*(1.95_i-0.975_i*X0) + 10*b0 - Y0;
}
inline I H(I X) { return X*X*(0.975_i*X-0.95_i); }
inline I Hp(I X) { return X*(2.925_i*X-1.9_i); }
inline I equilibrium(I b) {
    I c = hull(0.99_i,I(1));
    require(H(0.99_i)<10*b && H(I(1))>10*b && Hp(c).pos(), "root bracket");
    // A root exists and is unique there for EACH b. Use the mean value
    // theorem to shrink the interval, without assuming convergence.
    for (int j=0; j<6; ++j) {
        I guess = c.mid();
        c = intersect(c,guess+(10*b-H(guess))/Hp(c));
    }
    return c;
}

// Piecewise linear angle: (X-center,-Xdot)=r*(A,B), det((A,B),(da,db))=1.
// A,B are the coordinates at the left end. The first side in the first
// moving turn starts at cut, just past zero. Every other side starts at 0.
struct Arc {
    I A,B,h;
    int da,db;
    Arc(int quadrant,int cell,int n,I cut=I()) {
        constexpr int a[] = {1,0,-1,0,1};
        constexpr int b[] = {0,1,0,-1,0};
        int q = quadrant;
        da = a[q+1]-a[q];
        db = b[q+1]-b[q];
        I s = cell ? I::rat(cell,n) : cut;
        h = I::rat(cell+1,n)-s;
        require(h.pos(),"invalid angular step");
        A = I(a[q])+da*s;
        B = I(b[q])+db*s;
    }
    I A_range() const { return A+sweep(da*h); }
    I B_range() const { return B+sweep(db*h); }
};

template<typename T>
struct State {
    // w means the rescaled load gain for moving arcs and the fixed
    // equilibrium c for frozen arcs.
    T r,w;
    friend State operator+(State x,State y) { return {x.r+y.r,x.w+y.w}; }
    friend State sweep(State x) { return {sweep(x.r),sweep(x.w)}; }
    friend State inflate(State x) { return {inflate(x.r),inflate(x.w)}; }
    friend bool inside(State x,State y) {
        return inside(x.r,y.r) && inside(x.w,y.w);
    }
};
struct Range {
    I box;
    int count = 0;
    void add(I x) {
        box = count ? hull(box,x) : x;
        ++count;
    }
    I get() const {
        require(count>0,"empty range");
        return box;
    }
};
struct Tubes {
    Range r,den,w;
    void add(I rad,I D,I second) {
        r.add(rad);
        den.add(D);
        w.add(second);
    }
};

// Enclose the vector field on a cell in normalized time [0,1].
// In moving mode U is Xdot and C is Xddot. In frozen mode both have
// been divided by r, giving a smooth extension through r=0.
// rho is a scalar INPUT to the field for the feedback comparison.
template<bool moving>
State<Jet<moving>> field(Arc s,State<Jet<moving>> y,Jet<moving> E,
                         I& denominator,Jet<moving> rho={}) {
    using T = Jet<moving>;
    I A = s.A_range(), B = s.B_range();
    T r = y.r, x = A*r, U,C,g;
    if constexpr (moving) {
        T eps = scale_e*E;
        T b = b0+eps*y.w;
        U = -B*r;
        g = 0.006_i-0.195_i*x-0.2_i*b+rho;
        C = (0.248_i-0.78_i*x-2.925_i*(x*x))*U
            +0.1088_i-0.352_i*x-1.39_i*(x*x)-0.975_i*(x*(x*x))
            +10*b+10*(eps*g);
    } else {
        T c = y.w;
        U = -B;
        T f = c*(3.9_i-2.925_i*c)-I(1)+(3.9_i-5.85_i*c)*x-2.925_i*(x*x);
        T k = c*(2.925_i*c-1.9_i)+(2.925_i*c-0.95_i)*x+0.975_i*(x*x);
        C = -B*f-A*k;
    }
    T D = -A*C-B*U;
    denominator = D.v;
    require((!moving || r.v.pos()) && D.v.pos(),"angular denominator");
    State<T> v{s.h*(r*(s.db*U+s.da*C))/D,T()};
    if constexpr (moving) v.w = s.h*(r*g)/D;
    return v;
}
