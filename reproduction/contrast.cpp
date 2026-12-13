// Bounds for the illustration at the unknown switching rate. The already
// certified root interval, not an estimated single rate, is the input.
#include "flow.hpp"

int main() try {
    const I E = hull(9.9871_i,9.9872_i);
    const I eps = scale_e*E;
    I W0 = initial_speed(), r = X0-center_moving-W0, cut = -W0/r;
    require(W0.neg() && cut.pos() && cut<I::rat(1,mesh),"initial angle");
    Tubes tubes;
    Track<true> p({r,I()},E);
    for (int i=1; i<=12; ++i) p.turn(mesh,tubes,i==1 ? cut : I());
    I b12 = b0+eps*p.all.w.v;
    std::cout << "# mesh " << mesh << '\n';
    std::cout << "b12\t0\t" << b12 << '\n';
    for (int q=0; q<4; ++q) {
        for (int j=0; j<mesh; ++j) {
            auto box = p.step(Arc(q,j,mesh),tubes);
            I D = b0+eps*box.w.v-b_bracket;
            std::cout << "turn\t" << q*mesh+j << '\t' << D << '\n';
        }
    }
    I b13 = b0+eps*p.all.w.v;
    std::cout << "b13\t0\t" << b13 << '\n';
    // For linearly interpolated data |F''| <= 7.2 supplies an error
    // bound between adjacent nodes. Coordinates here are unscaled.
    for (int peak : {12,13}) {
        I load = peak==12 ? b12 : b13;
        require(inside(load,b_box),"load outside derivative box");
        I c = equilibrium(load);
        for (int j=-8; j<=15; ++j) {
            I x = I::rat(j,5000);
            I input = 1.29_i-x-c;
            Track<false> p0({input,c});
            p0.turn(mesh,tubes);
            std::cout << "F" << peak << '\t' << j << '\t'
                      << input-p0.all.r.v << '\n';
        }
    }
    std::cout << "# completed\n";
    return std::cout ? 0 : 1;
} catch (const std::exception& e) {
    std::cerr << e.what() << '\n';
    return 1;
}
