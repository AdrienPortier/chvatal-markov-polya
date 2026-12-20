// Exact dyadic interval certificate for the uniform sign comparison.
// Endpoint integers represent multiples of 2^-40. All intermediate
// arithmetic is checked or carried out in signed 128-bit integers.
#include <algorithm>
#include <array>
#include <cstdint>
#include <iostream>
#include <stdexcept>
#include <string>
#include <vector>

using Integer = std::int64_t;
using Wide = __int128_t;
constexpr Integer scale = Integer{1} << 40;
constexpr int cutoff = 52;

struct TooWide {};

Integer narrow(Wide value) {
    if (value < INT64_MIN || value > INT64_MAX) throw TooWide{};
    return static_cast<Integer>(value);
}

Wide floor_quotient(Wide numerator, Wide denominator) {
    if (denominator <= 0) throw TooWide{};
    Wide quotient = numerator / denominator;
    if (numerator % denominator < 0) --quotient;
    return quotient;
}

Wide ceil_quotient(Wide numerator, Wide denominator) {
    return -floor_quotient(-numerator, denominator);
}

struct Interval {
    Integer lo;
    Integer hi;

    Interval() : lo(0), hi(0) {}
    Interval(Integer value) : lo(narrow(Wide(value) * scale)), hi(lo) {}
    Interval(Integer lo, Integer hi) : lo(lo), hi(hi) {
        if (lo > hi) throw std::logic_error("empty interval");
    }

    static Interval rational(Integer numerator, Integer denominator) {
        return {narrow(floor_quotient(Wide(numerator) * scale, denominator)),
                narrow(ceil_quotient(Wide(numerator) * scale, denominator))};
    }

    Integer mid() const { return narrow(Wide(lo) + (Wide(hi) - lo) / 2); }
    Wide width() const { return Wide(hi) - lo; }
};

Interval operator+(Interval a, Interval b) {
    return {narrow(Wide(a.lo)+b.lo), narrow(Wide(a.hi)+b.hi)};
}

Interval operator-(Interval a, Interval b) {
    return {narrow(Wide(a.lo)-b.hi), narrow(Wide(a.hi)-b.lo)};
}

Interval operator-(Interval a) {
    return {narrow(-Wide(a.hi)), narrow(-Wide(a.lo))};
}

Interval operator*(Interval a, Interval b) {
    auto endpoints = {Wide(a.lo)*b.lo, Wide(a.lo)*b.hi,
                      Wide(a.hi)*b.lo, Wide(a.hi)*b.hi};
    return {narrow(floor_quotient(std::min(endpoints), scale)),
            narrow(ceil_quotient(std::max(endpoints), scale))};
}

Interval operator*(Interval a, Integer b) {
    if (b < 0) return {narrow(Wide(a.hi)*b), narrow(Wide(a.lo)*b)};
    return {narrow(Wide(a.lo)*b), narrow(Wide(a.hi)*b)};
}

Interval operator*(Integer a, Interval b) { return b*a; }

Interval operator/(Interval a, Interval b) {
    if (b.lo <= 0) throw TooWide{};
    return {narrow(floor_quotient(Wide(a.lo) * scale, a.lo < 0 ? b.lo : b.hi)),
            narrow(ceil_quotient(Wide(a.hi) * scale, a.hi < 0 ? b.hi : b.lo))};
}

Interval operator/(Interval a, Integer b) {
    return {narrow(floor_quotient(a.lo, b)), narrow(ceil_quotient(a.hi, b))};
}

Interval& operator+=(Interval& a, Interval b) { a = a+b; return a; }

Interval clip(Interval a, Interval allowed) {
    return {std::max(a.lo, allowed.lo), std::min(a.hi,allowed.hi)};
}

Interval symmetric(Interval bound) { return {-bound.hi, bound.hi}; }

Interval increasing_ratio(Interval x, Integer b) {
    // x/(1+b*x) is increasing wherever its denominator is positive.
    return {narrow(floor_quotient(Wide(x.lo)*scale, scale+Wide(b)*x.lo)),
            narrow(ceil_quotient(Wide(x.hi)*scale, scale+Wide(b)*x.hi))};
}

using Values = std::array<Interval, cutoff+1>;

// Pi_l(t) = 1 + t B_l + t^2 C_l(t), and D_l(t) = (Pi_l(t)-1)/t.
// At t=0 the recurrence evaluates the continuous extensions.
struct Coefficients {
    Values B, C, D, pi;
};

Coefficients coefficients(Interval x, Interval q, int fixed_count) {
    Coefficients a{};
    a.pi[0] = 1;
    for (int l=1; l<=cutoff; ++l) {
        a.B[l] = q*(l*(l+1)/2) - Interval(l*(l-1)/2);
        if (fixed_count && l>fixed_count) {
            a.C[l] = -(Interval(1)+x*a.B[l])/(x*x);
            a.D[l] = -Interval(1)/x;
            a.pi[l] = 0;
            continue;
        }
        Interval weight = q*l;
        Interval h = weight-Interval(l-1);
        // Collect C[l-1] before using interval arithmetic.
        Interval denominator = Interval(1)-weight*x;
        Interval numerator = (Interval(1)-(l-1)*x)*a.C[l-1]+h*(weight+a.B[l-1]);
        a.C[l] = numerator/denominator;
        a.D[l] = a.B[l] + x*a.C[l];
        a.pi[l] = clip(Interval(1)+x*a.D[l], Interval(0,2*scale));
    }
    return a;
}

using Box = std::array<Interval, 3>;

struct Coordinates {
    Interval x, y, z, rho, delta, w1, w3;
    bool empty;
};

Coordinates coordinates(Box box, int k) {
    Coordinates v{};
    v.z = box[0];
    v.y = box[1];
    v.delta = box[2];
    v.x = k ? Interval::rational(1,k) : v.z*v.y;
    if (!k) {
        Interval allowed(0,Interval::rational(1,cutoff).hi);
        if (v.x.lo>allowed.hi) {
            v.empty = true;
            return v;
        }
        v.x = clip(v.x,allowed);
    }
    Interval nx = Interval(1)+v.x+v.z;
    Interval eta = 3*(v.z+(Interval(1)+v.delta)*v.x)/nx;
    if (eta.lo>scale || eta.hi<0) {
        v.empty = true;
        return v;
    }
    eta = clip(eta,Interval(0,scale));
    v.rho = Interval(1)-eta;
    v.w1 = v.z*nx;
    v.w3 = 3*(Interval(1)+(Interval(1)+v.delta)*v.y);
    return v;
}

constexpr Integer power(Integer x, int n) {
    Integer answer=1;
    for (int i=0;i<n;++i) answer*=x;
    return answer;
}

enum class Verdict { unresolved, empty, signed_box };

Verdict certify(Box box, int k, int r, int sign) {
    Coordinates v = coordinates(box,k);
    if (v.empty) return Verdict::empty;
    Interval q = increasing_ratio(v.rho,1);
    Interval p = Interval(1)-q;
    Coefficients a = coefficients(v.x,q,k);
    Coefficients b = coefficients(v.y,q,r);
    Values t, mass;
    Interval normalizer(1);
    t[0] = mass[0] = 1;
    for (int s=1; s<=cutoff; ++s) {
        mass[s] = mass[s-1]*(Interval(1)+q*(s-1))/s;
        t[s] = mass[s]/(s+1);
        normalizer += mass[s];
    }
    normalizer += Interval(0, Interval::rational(cutoff+3,power(2,cutoff)).hi);
    Interval base = -(Interval(1)+(Interval(1)+v.z)*v.delta)/2;

    Interval e1;
    Interval average = a.C[0];
    for (int s=1; s<=cutoff; ++s) {
        average = (average/(s+1))*s + a.C[s]/(s+1);
        e1 += mass[s]*(average-a.C[s]);
    }

    Interval adjustment;
    // weight is (t_{i,j}-q^j t_{i,0})/(1-rho), with no division by 1-rho.
    for (int i=0;i<cutoff;++i) {
        Interval weight;
        Interval d = v.z*a.D[i];
        for (int j=1; j<=cutoff-i; ++j) {
            weight = q*weight+p*t[i+j-1]/(i+j+1);
            adjustment += weight*(d*b.B[j]+a.pi[i]*b.C[j]);
        }
    }

    Interval tail = Interval::rational(50*power(cutoff+1,6), power(2,cutoff+1));
    e1 += symmetric(tail);
    adjustment += symmetric((Interval(1)+v.z)*tail);
    Interval answer = base*normalizer + v.w1*e1 + v.w3*adjustment;
    bool correct_sign = sign>0 ? answer.lo>0 : answer.hi<0;
    return correct_sign ? Verdict::signed_box : Verdict::unresolved;
}

struct WorkItem { Box box; int depth; };

struct Counts {
    std::int64_t signed_boxes=0;
    std::int64_t empty_boxes=0;
};

Counts run(int k, int r, int sign) {
    Interval delta = sign>0 ? Interval(-2*scale,-scale) : Interval(0,scale);
    Interval z_limit = Interval::rational(cutoff+4,2*cutoff);
    Box initial;
    if (k) {
        initial = {Interval::rational(r,k), Interval::rational(1,r), delta};
    } else if (r) {
        auto z_from_k = Interval::rational(r,cutoff);
        initial = {Interval(0,std::min(z_limit.hi,z_from_k.hi)), Interval::rational(1,r), delta};
    } else {
        initial = {Interval(0,z_limit.hi), Interval(0,Interval::rational(1,cutoff).hi),delta};
    }
    std::vector<WorkItem> todo{{initial,0}};
    std::array<Integer,3> axis_weights{12,80,1};
    Counts counts;
    while (!todo.empty()) {
        auto [box,depth] = todo.back();
        todo.pop_back();
        try {
            Verdict verdict = certify(box,k,r,sign);
            if (verdict == Verdict::signed_box) {++counts.signed_boxes; continue;}
            if (verdict == Verdict::empty) {++counts.empty_boxes; continue;}
        } catch (TooWide&) {
            // Rounding and magnitude failures force subdivision.
        }
        int axis=0;
        for (int j=1;j<3;++j) {
            if (box[j].width()*axis_weights[j] > box[axis].width()*axis_weights[axis]) axis=j;
        }
        if (depth>=30 || box[axis].width()<=1) throw std::runtime_error(
            "unresolved at k="+std::to_string(k)+" r="+std::to_string(r)+" sign="+std::to_string(sign)+
            " leaves="+std::to_string(counts.signed_boxes+counts.empty_boxes)+
            " lower0="+std::to_string(box[0].lo)+
            " upper0="+std::to_string(box[0].hi)+
            " lower1="+std::to_string(box[1].lo)+
            " upper1="+std::to_string(box[1].hi)+
            " lower2="+std::to_string(box[2].lo)+
            " upper2="+std::to_string(box[2].hi));
        Integer middle = box[axis].mid();
        Box upper = box;
        upper[axis].lo = middle;
        box[axis].hi = middle;
        todo.push_back({upper,depth+1});
        todo.push_back({box,depth+1});
    }
    return counts;
}

struct Summary {
    Counts left, right;
    int pairs = 0;
};

void add_case(Summary& summary,int k,int r) {
    auto add = [](Counts& sum,Counts value) {
        sum.signed_boxes += value.signed_boxes;
        sum.empty_boxes += value.empty_boxes;
    };
    add(summary.left,run(k,r,1));
    add(summary.right,run(k,r,-1));
    ++summary.pairs;
}

void print(const char* label,Summary summary) {
    std::cout << label << ": initial pairs=" << summary.pairs
              << ", signed left=" << summary.left.signed_boxes
              << ", signed right=" << summary.right.signed_boxes
              << ", empty left=" << summary.left.empty_boxes
              << ", empty right=" << summary.right.empty_boxes << '\n';
}

int main() {
    try {
        Summary bulk, bounded_r, bounded_k;
        add_case(bulk,0,0);
        print("k and r at least the cutoff",bulk);
        for (int r=1;r<cutoff;++r) add_case(bounded_r,0,r);
        print("k at least the cutoff, r below",bounded_r);
        for (int k=1;k<cutoff;++k) {
            for (int r=1;r<=(k+4)/2;++r) add_case(bounded_k,k,r);
        }
        print("k below the cutoff",bounded_k);
    } catch (const std::exception& e) {
        std::cerr << e.what() << '\n';
        return 1;
    }
}

