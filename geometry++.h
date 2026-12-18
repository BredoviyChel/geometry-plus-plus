#pragma once

#include <cmath>
#include <limits>
#include <algorithm>
#include <iostream>
#include <stdexcept>

namespace geometry {

using ld = long double;

constexpr ld PI  = 3.14159265358979323846264338327950288L;
constexpr ld EPS = 1e-12L;
constexpr ld INF = std::numeric_limits<ld>::infinity();

inline bool is_zero(ld a)    { return std::abs(a) <= EPS; }
inline bool is_equal(ld a, ld b) { return std::abs(a - b) <= EPS; }
inline bool is_greater(ld a, ld b) { return a > b + EPS; }
inline bool is_less(ld a, ld b)    { return a < b - EPS; }
inline ld sq(ld a) { return a * a; }
inline ld sgn(ld a) { return is_zero(a) ? 0.0L : (is_greater(a, 0.0L) ? 1.0L : -1.0L); }

namespace dim2 {

using geometry::ld;
using geometry::PI;
using geometry::EPS;
using geometry::INF;
using geometry::is_zero;
using geometry::is_equal;
using geometry::is_greater;
using geometry::is_less;
using geometry::sq;
using geometry::sgn;

struct Point {
    ld x = 0.0L, y = 0.0L;
    Point() = default;
    Point(ld X, ld Y) : x(X), y(Y) {}
};
struct Vector {
    ld x = 0.0L, y = 0.0L;
    Vector() = default;
    Vector(ld X, ld Y) : x(X), y(Y) {}
    Vector(const Point& A, const Point& B) : x(B.x - A.x), y(B.y - A.y) {}
};
struct Line {
    ld A = 0.0L, B = 0.0L, C = 0.0L;
    Line() = default;
    Line(ld a, ld b, ld c) : A(a), B(b), C(c) {}
    Line(const Point& a, const Point& b) { if (sq(a.x - b.x) + sq(a.y - b.y) <= sq(EPS)) throw std::domain_error("Line through equal points"); A = a.y - b.y; B = b.x - a.x; C = a.x * b.y - a.y * b.x; }
    Line(const Point& a, const Vector& b) { if (sq(b.x) + sq(b.y) <= sq(EPS)) throw std::domain_error("Line with zero direction"); A = b.y; B = -b.x; C = -b.y * a.x + b.x * a.y; }
};
struct Segment {
    Point A, B;
    Segment() = default;
    Segment(const Point& a, const Point& b) : A(a), B(b) {}
    Segment(const Point& a, const Vector& b) : A(a), B(Point(a.x + b.x, a.y + b.y)) {}
};

inline Vector operator-(const Vector& a) { return Vector(-a.x, -a.y); }
inline Vector operator+(const Vector& a) { return a; }
inline Vector operator+(const Vector& a, const Vector& b) { return Vector(a.x + b.x, a.y + b.y); }
inline Vector operator-(const Vector& a, const Vector& b) { return a + (-b); }
inline Vector operator*(const Vector& a, ld k) { return Vector(a.x * k, a.y * k); }
inline Vector operator*(ld k, const Vector& a) { return a * k; }
inline Vector operator/(const Vector& a, ld k) { if (k == 0.0L) throw std::domain_error("Vector division by zero"); return Vector(a.x / k, a.y / k); }
inline Vector operator-(const Point& A, const Point& B) { return Vector(A.x - B.x, A.y - B.y); }
inline Point operator+(const Point& A, const Vector& a) { return Point(A.x + a.x, A.y + a.y); }
inline Point operator-(const Point& A, const Vector& a) { return A + (-a); }

inline ld dot(const Vector& a, const Vector& b) { return a.x * b.x + a.y * b.y; }
inline ld cross(const Vector& a, const Vector& b) { return a.x * b.y - a.y * b.x; }

inline Vector direction(const Line& a) { return Vector(-a.B, a.A); }
inline Vector normal(const Line& a) { return Vector(a.A, a.B); }

inline ld length_sq(const Vector& a) { return sq(a.x) + sq(a.y); }
inline ld length(const Vector& a) { return std::sqrt(length_sq(a)); }
inline ld length_sq(const Segment& a) { return length_sq(a.A - a.B); }
inline ld length(const Segment& a) { return std::sqrt(length_sq(a)); }

inline bool is_degenerate(const Vector& a) { return length_sq(a) <= sq(EPS); }
inline bool is_degenerate(const Segment& a) { return length_sq(a) <= sq(EPS); }
inline bool is_degenerate(const Line& a) { return sq(a.A) + sq(a.B) <= sq(EPS); }

inline ld dist_sq(const Point& A, const Point& B) { return length_sq(A - B); }
inline ld dist(const Point& A, const Point& B) { return std::sqrt(dist_sq(A, B)); }
inline ld dist(const Point& A, const Line& a) { ld t = length(normal(a)); if (is_zero(t)) return 0.0L; return std::abs(a.A * A.x + a.B * A.y + a.C) / t; }
inline ld dist_sq(const Point& A, const Line& a) { return sq(dist(A, a)); }
inline ld dist(const Line& a, const Point& A) { return dist(A, a); }
inline ld dist_sq(const Line& a, const Point& A) { return dist_sq(A, a); }
inline ld dist_sq(const Point& A, const Segment& a) {
    if (is_degenerate(a)) return dist_sq(A, a.A);
    Vector ab = a.B - a.A, ap = A - a.A;
    ld t = dot(ap, ab) / length_sq(ab);
    if (t <= 0.0L) return length_sq(A - a.A);
    if (t >= 1.0L) return length_sq(A - a.B);
    return sq(cross(ap, ab)) / length_sq(ab);
}
inline ld dist(const Point& A, const Segment& a) { return std::sqrt(dist_sq(A, a)); }
inline ld dist_sq(const Segment& a, const Point& A) { return dist_sq(A, a); }
inline ld dist(const Segment& a, const Point& A) { return dist(A, a); }

inline bool operator==(const Point& A, const Point& B) { return is_equal(A.x, B.x) && is_equal(A.y, B.y); }
inline bool operator!=(const Point& A, const Point& B) { return !(A == B); }
inline bool operator==(const Vector& a, const Vector& b) { return is_equal(a.x, b.x) && is_equal(a.y, b.y); }
inline bool operator!=(const Vector& a, const Vector& b) { return !(a == b); }
inline bool operator==(const Line& a, const Line& b) {
    ld la = std::sqrt(sq(a.A) + sq(a.B)), lb = std::sqrt(sq(b.A) + sq(b.B));
    if (is_zero(la) || is_zero(lb)) return false;
    ld t = (a.A * b.B - a.B * b.A) / (la * lb);
    if (!is_zero(t)) return false;
    return is_zero((a.A * b.C - b.A * a.C) / (la * lb)) && is_zero((a.B * b.C - b.B * a.C) / (la * lb));
}
inline bool operator!=(const Line& a, const Line& b) { return !(a == b); }
inline bool operator==(const Segment& a, const Segment& b) { return (a.A == b.A && a.B == b.B) || (a.A == b.B && a.B == b.A); }
inline bool operator!=(const Segment& a, const Segment& b) { return !(a == b); }

inline bool is_on_line(const Point& A, const Line& a) { if (is_degenerate(a)) return false; return is_zero(dist(A, a)); }
inline bool is_on_segment(const Point& A, const Segment& a) {
    if (is_degenerate(a)) return (A == a.A);
    if (!is_on_line(A, Line(a.A, a.B))) return false;
    return !is_less(A.x, std::min(a.A.x, a.B.x)) && !is_greater(A.x, std::max(a.A.x, a.B.x))
        && !is_less(A.y, std::min(a.A.y, a.B.y)) && !is_greater(A.y, std::max(a.A.y, a.B.y));
}

inline int intersect(const Line& a, const Line& b, Point& out) {
    ld la = std::sqrt(sq(a.A) + sq(a.B));
    ld lb = std::sqrt(sq(b.A) + sq(b.B));
    if (is_zero(la) || is_zero(lb)) return 0;
    ld det = a.A * b.B - a.B * b.A;
    ld t = det / (la * lb);
    if (is_zero(t)) {
        if (is_zero((a.A * b.C - b.A * a.C) / (la * lb)) &&
            is_zero((a.B * b.C - b.B * a.C) / (la * lb)))
            return -1;
        return 0;
    }
    out = Point((a.B * b.C - b.B * a.C) / det, (a.C * b.A - b.C * a.A) / det);
    return 1;
}
inline int intersect(const Segment& a, const Segment& b, Point& out) {
    if (is_degenerate(a)) {
        if (is_on_segment(a.A, b)) { out = a.A; return 1; }
        return 0;
    }
    if (is_degenerate(b)) {
        if (is_on_segment(b.A, a)) { out = b.A; return 1; }
        return 0;
    }
    Vector u = a.B - a.A;
    Vector v = b.B - b.A;
    Vector w = b.A - a.A;
    ld lu = length(u);
    ld lv = length(v);
    ld d1 = cross(u, b.A - a.A) / lu;
    ld d2 = cross(u, b.B - a.A) / lu;
    ld d3 = cross(v, a.A - b.A) / lv;
    ld d4 = cross(v, a.B - b.A) / lv;
    if (is_zero(d1) && is_zero(d2) &&
        is_zero(d3) && is_zero(d4)) {
        Vector dir = u / lu;
        ld t1 = dot(b.A - a.A, dir);
        ld t2 = dot(b.B - a.A, dir);
        if (t1 > t2) std::swap(t1, t2);
        ld l = std::max(0.0L, t1);
        ld r = std::min(lu, t2);
        if (is_greater(l, r)) return 0;
        if (is_equal(l, r)) { out = a.A + dir * ((l + r) / 2.0L); return 1; }
        return -1;
    }
    if (is_on_segment(a.A, b)) { out = a.A; return 1; }
    if (is_on_segment(a.B, b)) { out = a.B; return 1; }
    if (is_on_segment(b.A, a)) { out = b.A; return 1; }
    if (is_on_segment(b.B, a)) { out = b.B; return 1; }
    if (sgn(d1) * sgn(d2) < 0 && sgn(d3) * sgn(d4) < 0) {
        ld det = cross(u, v);
        if (det == 0.0L) return 0;
        ld t = cross(w, v) / det;
        out = a.A + u * t;
        return 1;
    }
    return 0;
}

inline int intersect(const Line& a, const Segment& b, Point& out) {
    if (is_degenerate(a) || is_degenerate(b)) {
        if (is_degenerate(b)) {
            if (is_on_line(b.A, a)) { out = b.A; return 1; }
            return 0;
        }
        return 0;
    }
    ld len = length(normal(a));
    ld s1 = (a.A * b.A.x + a.B * b.A.y + a.C) / len;
    ld s2 = (a.A * b.B.x + a.B * b.B.y + a.C) / len;
    if (is_zero(s1) && is_zero(s2)) return -1;
    if (is_zero(s1)) { out = b.A; return 1; }
    if (is_zero(s2)) { out = b.B; return 1; }
    if (sgn(s1) == sgn(s2)) return 0;
    ld t = s1 / (s1 - s2);
    out = b.A + (b.B - b.A) * t;
    return 1;
}
inline int intersect(const Segment& b, const Line& a, Point& out) { return intersect(a, b, out); }

inline bool is_intersect(const Line& a, const Line& b) { Point out; return intersect(a, b, out) != 0; }
inline bool is_intersect(const Segment& a, const Segment& b) { Point out; return intersect(a, b, out) != 0; }
inline bool is_intersect(const Line& a, const Segment& b) { Point out; return intersect(a, b, out) != 0; }
inline bool is_intersect(const Segment& a, const Line& b) { return is_intersect(b, a); }

inline ld dist(const Line& a, const Line& b) {
    if (is_degenerate(a) || is_degenerate(b)) return 0.0L;
    Point out;
    int t = intersect(a, b, out);
    if (t == 1 || t == -1) return 0.0L;
    return dist(Point(0, 0) - normal(a) * (a.C / length_sq(normal(a))), b);
}
inline ld dist_sq(const Line& a, const Line& b) { return sq(dist(a, b)); }
inline ld dist(const Line& a, const Segment& b) {
    if (is_degenerate(a)) return 0.0L;
    if (is_degenerate(b)) return dist(b.A, a);
    Point out;
    if (intersect(a, b, out) != 0) return 0.0L;
    return std::min(dist(b.A, a), dist(b.B, a));
}
inline ld dist_sq(const Line& a, const Segment& b) { return sq(dist(a, b)); }
inline ld dist(const Segment& a, const Line& b) { return dist(b, a); }
inline ld dist_sq(const Segment& a, const Line& b) { return sq(dist(b, a)); }
inline ld dist(const Segment& a, const Segment& b) {
    if (is_degenerate(a) || is_degenerate(b)) {
        if (is_degenerate(a) && is_degenerate(b)) return dist(a.A, b.A);
        if (is_degenerate(a)) return dist(a.A, b);
        return dist(b.A, a);
    }
    Point out;
    if (intersect(a, b, out) != 0) return 0.0L;
    return std::min({dist(a.A, b), dist(a.B, b), dist(b.A, a), dist(b.B, a)});
}
inline ld dist_sq(const Segment& a, const Segment& b) { return sq(dist(a, b)); }

inline Vector normalize(const Vector& a) { ld t = length(a); if (is_zero(t)) return Vector(0, 0); return a / t; }
inline Line normalize(const Line& a) { ld t = std::sqrt(sq(a.A) + sq(a.B)); if (is_zero(t)) throw std::domain_error("Degenerate line"); return Line(a.A / t, a.B / t, a.C / t); }

inline ld angle_orient(const Vector& a, const Vector& b) { return std::atan2(cross(a, b), dot(a, b)); }
inline ld angle(const Vector& a, const Vector& b) { return std::atan2(std::abs(cross(a, b)), dot(a, b)); }

inline std::istream& operator>>(std::istream& in, Point& A) { return in >> A.x >> A.y; }
inline std::istream& operator>>(std::istream& in, Vector& a) { return in >> a.x >> a.y; }
inline std::ostream& operator<<(std::ostream& out, const Point& A) { return out << "(" << A.x << ", " << A.y << ")"; }
inline std::ostream& operator<<(std::ostream& out, const Vector& a) { return out << "(" << a.x << ", " << a.y << ")"; }
inline std::istream& operator>>(std::istream& in, Line& l) { return in >> l.A >> l.B >> l.C; }
inline std::istream& operator>>(std::istream& in, Segment& s) { return in >> s.A >> s.B; }
inline std::ostream& operator<<(std::ostream& out, const Line& a) { return out << a.A << "x + " << a.B << "y + " << a.C << " = 0"; }
inline std::ostream& operator<<(std::ostream& out, const Segment& s) { return out << "[" << s.A << ", " << s.B << "]"; }

}

namespace dim3 {

using geometry::ld;
using geometry::PI;
using geometry::EPS;
using geometry::INF;
using geometry::is_zero;
using geometry::is_equal;
using geometry::is_greater;
using geometry::is_less;
using geometry::sq;
using geometry::sgn;

}

}
