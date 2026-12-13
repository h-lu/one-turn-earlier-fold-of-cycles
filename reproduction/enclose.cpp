// Generate enclosures only. audit.py checks every inequality used in the text.
#include "feedback.hpp"

using std::string;

void emit(const string& key,I x) {
    std::cout << key << '\t' << x << '\n';
}

void tube_output(const string& label,const Tubes& t) {
    emit(label+".r",t.r.get());
    emit(label+".den",t.den.get());
    emit(label+".second",t.w.get());
    std::cout << "# " << label << " cells " << t.den.count << '\n';
}

// First return of the frozen equations in coordinates (r,c).
void strip() {
#ifdef REFINED
    constexpr int n = 220;
#else
    constexpr int n = 110;
#endif
    I c = equilibrium(b_box);
    emit("eq",c);
    Range px,fb,fxx,outputs,times;
    Tubes tubes;
    for (int i=0; i<n; ++i) {
        I X = 1.285_i+hull(I::rat(11*i,1000*n),I::rat(11*(i+1),1000*n));
        Track<false> p({X-c,c});
        p.turn(mesh,tubes);
        auto y = p.all.r;
        px.add(y.a);
        fb.add(10*(y.a-I(1)-y.b)/Hp(c));
        fxx.add(-2*y.c);
        outputs.add(y.v+c);
        times.add(p.time);
    }
    emit("strip.Px",px.get());
    emit("strip.Fb",fb.get());
    emit("strip.Fxx",fxx.get());
    emit("strip.Xout",outputs.get());
    emit("strip.T",times.get());
    tube_output("strip",tubes);

    auto point = [&](I load,const string& name) {
        I e = equilibrium(load);
        I r = X_ref-e;
        Track<false> p({r,e});
        Tubes special;
        p.turn(mesh,special);
        emit(name+".F",r-p.all.r.v);
        emit(name+".Fx",p.all.r.a-I(1));
    };
    point(b_ref-0.0000000000002_i,"fold.lo");
    point(b_ref+0.0000000000002_i,"fold.hi");
    point(b_bracket,"fold.box");
}

// Once the frozen copy exits, prove contraction near zero in the
// nonsingular extension, and a strict decrease at all larger amplitudes.
void rest() {
#ifdef REFINED
    constexpr int refine = 2, steps = 96;
#else
    constexpr int refine = 1, steps = 64;
#endif
    I c = equilibrium(b_box);
    Range derivative,increment,times;
    Tubes tubes;
    auto segment = [&](int first,int last,int divisor,bool near_zero) {
        int n = divisor*refine;
        for (int i=first*refine; i<last*refine; ++i) {
            I r = hull(I::rat(i,n),I::rat(i+1,n));
            Track<false> p({r,c});
            p.turn(steps,tubes);
            auto y = p.all.r;
            if (near_zero) {
                derivative.add(y.a);
            } else {
                // Center the displacement itself to keep the -1.
                increment.add(p.center.r-r.mid()+(y.a-I(1))*(r-r.mid())+y.b*(c-c.mid()));
            }
            times.add(p.time);
        }
    };
    segment(0,30,1000,true);
    segment(30,280,1000,false);
    segment(1400,1450,5000,false);
    emit("rest.derivative",derivative.get());
    emit("rest.increment",increment.get());
    emit("rest.T",times.get());
    tube_output("rest",tubes);
}

struct Release {
    I speed = initial_speed();
    I r = X0-center_moving-speed;
    I cut = -speed/r;
    Release() {
        require(speed.neg() && cut.pos() && cut<I::rat(1,mesh),"initial position");
    }
};

// Follow the entire rate family at once. This calculation also bounds
// all admissible feedback changes after peak 12.
void family() {
    Release start;
    emit("release.speed",start.speed);
    emit("release.cut",start.cut);
    I E = hull(9.5_i,10.2_i);
    Track<true> p({start.r,I()},E);
    Tubes incoming;
    Range prior,all_times;
    auto peak = [&]() { return center_moving+p.all.r.v; };
    for (int i=1; i<=12; ++i) {
        p.turn(mesh,incoming,i==1 ? start.cut : I());
        if (i<12) prior.add(peak());
        all_times.add(p.time);
        emit("peak."+std::to_string(i)+".X",peak());
        emit("peak."+std::to_string(i)+".w",p.all.w.v);
    }
    tube_output("incoming",incoming);
    emit("prior.X",prior.get());
    emit("incoming.T",all_times.get());
    emit("family.q12",gate-peak());
    emit("family.dq12",-p.all.r.c);
    emit("family.dw12",p.all.w.c);
    I W = p.center.w, dW = p.all.w.c;

    Tubes last;
    Comparison error;
    p.time = I();
    for (int q=0; q<4; ++q) {
        for (int j=0; j<mesh; ++j) {
            Arc s(q,j,mesh);
            auto box = p.step(s,last);
            error.step(s,box,E);
        }
        if (q==2) emit("last.at_side3",p.all.w.v);
    }
    emit("peak.13.X",peak());
    emit("peak.13.w",p.all.w.v);
    emit("family.q13",gate-peak());
    emit("family.dw13",p.all.w.c);
    emit("family.J",p.center.w-W+(p.all.w.c-dW)*(E-E.mid()));
    emit("family.dJ",p.all.w.c-dW);
    emit("last.T",p.time);
    tube_output("last",last);
    tube_output("comparison",error.tubes);
    emit("comparison.trial_r",error.trial_r.get());
    emit("comparison.trial_w",error.trial_w.get());
    emit("comparison.err_r",error.r);
    emit("comparison.err_w",error.w);
}

// Fixed rates only for the anchor, gate signs, and narrower root brackets.
void single(I E,const string& label) {
    Release s;
    Track<true> p({s.r,I()},E);
    Tubes tubes;
    for (int i=1; i<=12; ++i) p.turn(mesh,tubes,i==1 ? s.cut : I());
    emit(label+".q12",gate-center_moving-p.all.r.v);
    emit(label+".w12",p.all.w.v);
    emit(label+".b12",b0+scale_e*E*p.all.w.v);
    p.turn(mesh,tubes);
    emit(label+".b13",b0+scale_e*E*p.all.w.v);
}

int main() try {
    std::cout << "# key, lower, upper (tab separated, outward decimals)\n";
    std::cout << "# bits " << bits << " degree " << degree << " mesh " << mesh << '\n';
    strip();
    rest();
    family();
    single(9.5_i,"9.5");
    single(9.6666_i,"9.6666");
    single(9.6667_i,"9.6667");
    single(9.8_i,"9.8");
    single(9.9871_i,"9.9871");
    single(9.9872_i,"9.9872");
    single(10.2_i,"10.2");
    std::cout << "# completed\n";
    return std::cout ? 0 : 1;
} catch (const std::exception& e) {
    std::cerr << "Enclosure failed: " << e.what() << '\n';
    return 1;
}
