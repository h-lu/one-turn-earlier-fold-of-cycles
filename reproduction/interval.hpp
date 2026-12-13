#pragma once
// Closed intervals on a fixed dyadic grid. C++20 specifies that signed
// right shifts round down. All work, including decimal output, is integer.
#include <algorithm>
#include <cstdint>
#include <cstdlib>
#include <iostream>
#include <limits>
#include <stdexcept>
#include <string>
#include <string_view>

using Z = std::int64_t;
using Wide = __int128;
#ifdef REFINED
constexpr int bits = 56;
#else
constexpr int bits = 54;
#endif
constexpr Z unit = Z(1) << bits;
static_assert(std::numeric_limits<Z>::digits == 63 && (-3 >> 1) == -2);

inline void require(bool ok, std::string_view s) {
    if (!ok) throw std::runtime_error(std::string(s));
}

inline Z narrow(Wide x) {
    // Leave the most negative value unused so that negation is exact.
    constexpr Wide cap = std::numeric_limits<Z>::max();
    if (x < -cap || x > cap) throw std::overflow_error("dyadic range exceeded");
    return Z(x);
}
inline Wide floor_ratio(Wide a, Wide b) {
    if (b <= 0) throw std::domain_error("non-positive denominator");
    return a >= 0 ? a/b : -1 - ((-1-a)/b);
}

struct I {
    Z l = 0, h = 0;
    I() = default;
    explicit I(int a) : l(narrow(Wide(a)*unit)), h(l) {}

    static I raw(Z lo, Z hi) {
        if (lo > hi) throw std::domain_error("empty interval");
        I x;
        x.l = lo;
        x.h = hi;
        return x;
    }
    static I rat(Wide a, Wide b) {
        // At most 21 digits in the numerator, so |a|*2^56 < 2^127.
        return raw(narrow(floor_ratio(a*unit,b)), narrow(-floor_ratio(-a*unit,b)));
    }
    I mid() const {
        Z m = narrow((Wide(l)+h) >> 1);
        return raw(m,m);
    }
    bool pos() const { return l > 0; }
    bool neg() const { return h < 0; }
};

inline I decimal(std::string_view s) {
    bool neg = s.starts_with('-'), dot = false, seen = false;
    if (neg) s.remove_prefix(1);
    require(s.size() <= 21, "bad decimal length");
    Wide n = 0, k = 1;
    for (char ch : s) {
        if (ch == '.' && !dot) {
            dot = true;
            continue;
        }
        require(ch >= '0' && ch <= '9', "bad decimal");
        n = n*10 + ch-'0';
        if (dot) k *= 10;
        seen = true;
    }
    require(seen, "empty decimal");
    return I::rat(neg ? -n : n,k);
}
// A raw literal operator gets the digits, never a floating-point value.
inline I operator""_i(const char* s) { return decimal(s); }
inline I hull(I a,I b) { return I::raw(std::min(a.l,b.l),std::max(a.h,b.h)); }
inline I intersect(I a,I b) { return I::raw(std::max(a.l,b.l),std::min(a.h,b.h)); }
inline bool inside(I a,I b) { return a.l > b.l && a.h < b.h; }
inline bool operator<(I a,I b) { return a.h < b.l; }
inline bool operator>(I a,I b) { return b < a; }
inline I operator-(I a) { return I::raw(-a.h,-a.l); }
inline I operator+(I a,I b) {
    return I::raw(narrow(Wide(a.l)+b.l),narrow(Wide(a.h)+b.h));
}
inline I operator-(I a,I b) {
    return I::raw(narrow(Wide(a.l)-b.h),narrow(Wide(a.h)-b.l));
}
inline I operator*(int n,I a) {
    Wide x = Wide(n)*a.l, y = Wide(n)*a.h;
    return I::raw(narrow(std::min(x,y)),narrow(std::max(x,y)));
}
inline I down_up(Wide lo,Wide hi) {
    return I::raw(narrow(lo >> bits),narrow(-((-hi) >> bits)));
}
inline I operator*(I a,I b) {
    // Exact products of two grid numerators fit in a signed wide word.
    Wide ll = Wide(a.l)*b.l, lh = Wide(a.l)*b.h;
    Wide hl = Wide(a.h)*b.l, hh = Wide(a.h)*b.h;
    return down_up(std::min({ll,lh,hl,hh}),std::max({ll,lh,hl,hh}));
}
inline I operator/(I a,I b) {
    if (!b.pos()) throw std::domain_error("denominator not certified positive");
    return I::raw(narrow(floor_ratio(Wide(a.l)*unit, a.l<0 ? b.l : b.h)),
                  narrow(-floor_ratio(-Wide(a.h)*unit, a.h<0 ? b.h : b.l)));
}
inline I operator/(I a,int n) {
    return I::raw(narrow(floor_ratio(a.l,n)),narrow(-floor_ratio(-Wide(a.h),n)));
}
inline I sweep(I a) { return hull(I(),a); }
inline I inflate(I a) {
    Z d = narrow(((Wide(a.h)-a.l) >> 2) + 256);
    return a + I::raw(-d,d);
}
inline I upper(I a) { return I::raw(a.h,a.h); }
inline I magnitude(I a) { return upper(hull(-a,a)); }
inline I symmetric(I a) {
    require(a.l >= 0, "negative radius");
    return I::raw(-a.h,a.h);
}

// Export also with outward rounding. There is no dependency on printf,
// the current locale, libm or the floating-point rounding mode.
inline std::string bound(Z a,int dir) {
    constexpr Z scale = 1000000000000000;
    Z n = narrow(dir*floor_ratio(Wide(dir)*a*scale,unit));
    Z m = std::abs(n);
    return (n<0 ? "-" : "") + std::to_string(m/scale) + "."
           + std::to_string(scale+m%scale).substr(1);
}
inline std::ostream& operator<<(std::ostream& o,I x) {
    return o << bound(x.l,1) << '\t' << bound(x.h,-1);
}
