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
inline ld degrees_to_radians(ld degrees) { return degrees * (PI / 180.0L); }
inline ld radians_to_degrees(ld radians) { return radians * (180.0L / PI); }
inline ld clamp(ld x, ld l, ld r) { if (l > r) throw std::domain_error("Invalid clamp range"); if (x < l) return l; if (x > r) return r; return x; }
inline ld normalize_angle(ld alpha) { ld t = std::fmod(alpha, 2.0L * PI); if (t < 0.0L) t += 2.0L * PI; if (t >= 2.0L * PI) t = 0.0L; return t == 0.0L ? 0.0L : t; }
inline bool is_finite(ld a) { return std::isfinite(a); }
inline ld lerp(ld a, ld b, ld t) { return a * (1.0L - t) + b * t; }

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
using geometry::degrees_to_radians;
using geometry::radians_to_degrees;
using geometry::clamp;
using geometry::normalize_angle;
using geometry::is_finite;
using geometry::lerp;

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
struct Circle {
    Point O;
    ld R;
    Circle() : O(), R(0) {}
    Circle(const Point& O, ld R) : O(O), R(R) { if (!std::isfinite(O.x) || !std::isfinite(O.y) || !std::isfinite(R) || R < 0) throw std::domain_error("Invalid circle"); }
    Circle(const Point& O, const Point& A) : Circle(O, std::hypot(A.x - O.x, A.y - O.y)) {}
    Circle(const Point& A, const Point& B, const Point& C) {
        ld ab = std::hypot(B.x - A.x, B.y - A.y);
        ld bc = std::hypot(C.x - B.x, C.y - B.y);
        ld ca = std::hypot(A.x - C.x, A.y - C.y);
        if (!std::isfinite(ab) || !std::isfinite(bc) || !std::isfinite(ca)) throw std::domain_error("Invalid circle points");
        const Point* p = &A;
        const Point* q = &B;
        const Point* r = &C;
        if (bc > ab && bc >= ca) {
            p = &B;
            q = &C;
            r = &A;
        }
        else if (ca > ab && ca > bc) {
            p = &C;
            q = &A;
            r = &B;
        }
        ld ux = q->x - p->x;
        ld uy = q->y - p->y;
        ld vx = r->x - p->x;
        ld vy = r->y - p->y;
        ld lu = std::hypot(ux, uy);
        ld lv = std::hypot(vx, vy);
        if (is_zero(lu) || is_zero(lv)) throw std::domain_error("Invalid circle points");
        ld h = (ux / lu) * vy - (uy / lu) * vx;
        if (is_zero(h)) throw std::domain_error("Collinear circle points");
        ld d = h / lv;
        ld x = (lu * (vy / lv) - lv * (uy / lu)) / (2.0L * d);
        ld y = (lv * (ux / lu) - lu * (vx / lv)) / (2.0L * d);
        *this = Circle(Point(p->x + x, p->y + y), std::hypot(x, y));
    }
};

inline bool is_finite(const Point& A) { return is_finite(A.x) && is_finite(A.y); }
inline bool is_finite(const Vector& a) { return is_finite(a.x) && is_finite(a.y); }
inline bool is_finite(const Line& a) { return is_finite(a.A) && is_finite(a.B) && is_finite(a.C); }
inline bool is_finite(const Segment& a) { return is_finite(a.A) && is_finite(a.B); }
inline bool is_finite(const Circle& c) { return is_finite(c.O) && is_finite(c.R); }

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

inline Vector& operator+=(Vector& a, const Vector& b) { a = a + b; return a; }
inline Vector& operator-=(Vector& a, const Vector& b) { a = a - b; return a; }
inline Vector& operator*=(Vector& a, ld k) { a = a * k; return a; }
inline Vector& operator/=(Vector& a, ld k) { a = a / k; return a; }
inline Point& operator+=(Point& A, const Vector& a) { A.x += a.x; A.y += a.y; return A; }
inline Point& operator-=(Point& A, const Vector& a) { A.x -= a.x; A.y -= a.y; return A; }

inline ld dot(const Vector& a, const Vector& b) { return a.x * b.x + a.y * b.y; }
inline ld cross(const Vector& a, const Vector& b) { return a.x * b.y - a.y * b.x; }
inline Vector perpendicular(const Vector& a) { return Vector(-a.y, a.x); }
inline Vector rotate(const Vector& a, ld alpha) { ld c = std::cos(alpha), s = std::sin(alpha); return Vector(a.x * c - a.y * s, a.x * s + a.y * c); }
inline Point rotate(const Point& A, ld alpha) { Vector a = rotate(Vector(A.x, A.y), alpha); return Point(a.x, a.y); }
inline Point rotate(const Point& A, const Point& O, ld alpha) { return O + rotate(A - O, alpha); }
inline Circle rotate(const Circle& c, const Point& O, ld alpha) { return Circle(rotate(c.O, O, alpha), c.R); }
inline Circle rotate(const Circle& c, ld alpha) { return Circle(rotate(c.O, alpha), c.R); }

inline Vector direction(const Line& a) { return Vector(-a.B, a.A); }
inline Vector normal(const Line& a) { return Vector(a.A, a.B); }

inline ld length_sq(const Vector& a) { return sq(a.x) + sq(a.y); }
inline ld length(const Vector& a) { return std::hypot(a.x, a.y); }
inline ld length_sq(const Segment& a) { return length_sq(a.A - a.B); }
inline ld length(const Segment& a) { return length(a.A - a.B); }
inline ld radius(const Circle& c) { return c.R; }
inline ld diameter(const Circle& c) { return 2.0L * c.R; }
inline ld area(const Circle& c) { return PI * sq(c.R); }
inline ld circumference(const Circle& c) { return 2.0L * PI * c.R; }
inline ld arc_length(const Circle& c, ld alpha) { return c.R * std::abs(alpha); }
inline ld sector_area(const Circle& c, ld alpha) { return sq(c.R) * std::abs(alpha) / 2.0L; }
inline ld chord_length(const Circle& c, ld alpha) { return 2.0L * c.R * std::abs(std::sin(alpha / 2.0L)); }

inline bool is_degenerate(const Vector& a) { return is_zero(length(a)); }
inline bool is_degenerate(const Segment& a) { return is_zero(length(a)); }
inline bool is_degenerate(const Line& a) { return is_degenerate(normal(a)); }
inline bool is_degenerate(const Circle& c) { return is_zero(c.R); }

inline Vector projection(const Vector& a, const Vector& b) { if (is_degenerate(b)) throw std::domain_error("Projection onto zero vector"); return b * (dot(a, b) / length_sq(b)); }
inline Point projection(const Point& A, const Line& l) { if (is_degenerate(l)) throw std::domain_error("Projection onto degenerate line"); Vector n = normal(l); ld t = (l.A * A.x + l.B * A.y + l.C) / length_sq(n); return A - n * t; }
inline Point projection(const Point& A, const Segment& a) {
    if (is_degenerate(a)) return a.A;
    Vector ab = a.B - a.A;
    ld len = length(ab);
    Vector u = ab / len;
    ld t = dot(A - a.A, u);
    if (t <= 0.0L) return a.A;
    if (t >= len) return a.B;
    return a.A + u * t;
}
inline Vector reflection(const Vector& a, const Vector& b) { return projection(a, b) * 2.0L - a; }
inline Point reflection(const Point& A, const Line& l) { Point H = projection(A, l); return H + (H - A); }
inline Point reflection(const Point& A, const Point& O) { return O + (O - A); }
inline Vector resize(const Vector& a, ld len) {
    if (!is_finite(a) || !is_finite(len)) throw std::domain_error("Non-finite vector or length");
    if (len < 0.0L) throw std::domain_error("Negative vector length");
    if (len == 0.0L) return Vector(0, 0);
    ld t = length(a);
    if (is_zero(t)) throw std::domain_error("Cannot resize zero vector");
    return (a / t) * len;
}
inline Circle resize(const Circle& c, ld R) { return Circle(c.O, R); }


inline Point lerp(const Point& A, const Point& B, ld t) { return Point(lerp(A.x, B.x, t), lerp(A.y, B.y, t)); }
inline Vector lerp(const Vector& a, const Vector& b, ld t) { return Vector(lerp(a.x, b.x, t), lerp(a.y, b.y, t)); }
inline Point lerp(const Segment& a, ld t) { return lerp(a.A, a.B, t); }
inline Point midpoint(const Point& A, const Point& B) { return lerp(A, B, 0.5L); }
inline Point midpoint(const Segment& a) { return lerp(a, 0.5L); }
inline Point divide(const Point& A, const Point& B, ld m, ld n) {
    if (!is_finite(m) || !is_finite(n)) throw std::domain_error("Non-finite division ratio");
    if (m < 0.0L || n < 0.0L || (m == 0.0L && n == 0.0L)) throw std::domain_error("Invalid division ratio");
    ld k = std::max(m, n);
    m /= k; n /= k;
    return lerp(A, B, m / (m + n));
}
inline Point divide(const Segment& a, ld m, ld n) { return divide(a.A, a.B, m, n); }

inline int orientation(const Point& A, const Point& B, const Point& C) {
    Vector ab = B - A, bc = C - B, ca = A - C;
    ld lab = length(ab), lbc = length(bc), lca = length(ca);
    ld len = std::max({lab, lbc, lca});
    if (is_zero(len)) return 0;
    if (lab == len) return static_cast<int>(sgn(cross(ab / lab, C - A)));
    if (lbc == len) return static_cast<int>(sgn(cross(bc / lbc, A - B)));
    return static_cast<int>(sgn(cross(ca / lca, B - C)));
}
inline bool is_collinear(const Point& A, const Point& B, const Point& C) { return orientation(A, B, C) == 0; }

inline Line parallel(const Point& A, const Line& l) { if (is_degenerate(l)) throw std::domain_error("Degenerate line"); return Line(l.A, l.B, -l.A * A.x - l.B * A.y); }
inline Line parallel(const Line& l, const Point& A) { return parallel(A, l); }
inline Line perpendicular(const Point& A, const Line& l) { if (is_degenerate(l)) throw std::domain_error("Degenerate line"); return Line(A, normal(l)); }
inline Line perpendicular(const Line& l, const Point& A) { return perpendicular(A, l); }

inline bool is_parallel(const Vector& a, const Vector& b) { if (is_degenerate(a) || is_degenerate(b)) return false; return is_zero(cross(a / length(a), b / length(b))); }
inline bool is_parallel(const Line& a, const Line& b) { return is_parallel(normal(a), normal(b)); }
inline bool is_parallel(const Segment& a, const Segment& b) { return is_parallel(a.B - a.A, b.B - b.A); }
inline bool is_perpendicular(const Vector& a, const Vector& b) { if (is_degenerate(a) || is_degenerate(b)) return false; return is_zero(dot(a / length(a), b / length(b))); }
inline bool is_perpendicular(const Line& a, const Line& b) { return is_perpendicular(normal(a), normal(b)); }
inline bool is_perpendicular(const Segment& a, const Segment& b) { return is_perpendicular(a.B - a.A, b.B - b.A); }

inline ld signed_dist(const Point& A, const Line& l) { ld t = length(normal(l)); if (is_zero(t)) throw std::domain_error("Degenerate line"); return (l.A * A.x + l.B * A.y + l.C) / t; }
inline ld signed_dist(const Line& l, const Point& A) { return signed_dist(A, l); }
inline int side(const Point& A, const Line& l) { return static_cast<int>(sgn(signed_dist(A, l))); }
inline int side(const Line& l, const Point& A) { return side(A, l); }
inline bool is_same_side(const Point& A, const Point& B, const Line& l) { return side(A, l) * side(B, l) > 0; }
inline bool is_same_side(const Line& l, const Point& A, const Point& B) { return is_same_side(A, B, l); }
inline bool is_same_side(const Point& A, const Line& l, const Point& B) { return is_same_side(A, B, l); }

inline ld dist_sq(const Point& A, const Point& B) { return length_sq(A - B); }
inline ld dist(const Point& A, const Point& B) { return length(A - B); }
inline ld dist(const Point& A, const Line& a) { if (is_degenerate(a)) return 0.0L; return std::abs(signed_dist(A, a)); }
inline ld dist_sq(const Point& A, const Line& a) { return sq(dist(A, a)); }
inline ld dist(const Line& a, const Point& A) { return dist(A, a); }
inline ld dist_sq(const Line& a, const Point& A) { return dist_sq(A, a); }
inline ld dist_sq(const Point& A, const Segment& a) { return dist_sq(A, projection(A, a)); }
inline ld dist(const Point& A, const Segment& a) { return dist(A, projection(A, a)); }
inline ld dist_sq(const Segment& a, const Point& A) { return dist_sq(A, a); }
inline ld dist(const Segment& a, const Point& A) { return dist(A, a); }
inline ld signed_dist(const Point& A, const Circle& c) { return dist(A, c.O) - c.R; }
inline ld signed_dist(const Circle& c, const Point& A) { return signed_dist(A, c); }
inline ld dist(const Point& A, const Circle& c) { return std::abs(signed_dist(A, c)); }
inline ld dist(const Circle& c, const Point& A) { return dist(A, c); }
inline ld dist_sq(const Point& A, const Circle& c) { return sq(signed_dist(A, c)); }
inline ld dist_sq(const Circle& c, const Point& A) { return dist_sq(A, c); }
inline ld dist(const Line& l, const Circle& c) { if (is_degenerate(l)) return 0; return std::max(0.0L, dist(c.O, l) - c.R); }
inline ld dist(const Circle& c, const Line& l) { return dist(l, c); }
inline ld dist_sq(const Line& l, const Circle& c) { return sq(dist(l, c)); }
inline ld dist_sq(const Circle& c, const Line& l) { return dist_sq(l, c); }
inline ld dist(const Segment& s, const Circle& c) {
    ld d_min = dist(c.O, s);
    ld d_max = std::max(dist(c.O, s.A), dist(c.O, s.B));
    return std::max(0.0L, std::max(d_min - c.R, c.R - d_max));
}
inline ld dist(const Circle& c, const Segment& s) { return dist(s, c); }
inline ld dist_sq(const Segment& s, const Circle& c) { return sq(dist(s, c)); }
inline ld dist_sq(const Circle& c, const Segment& s) { return dist_sq(s, c); }
inline ld dist(const Circle& a, const Circle& b) { ld d = dist(a.O, b.O); return std::max(0.0L, std::max(d - a.R - b.R, std::abs(a.R - b.R) - d)); }
inline ld dist_sq(const Circle& a, const Circle& b) { return sq(dist(a, b)); }


inline bool operator==(const Point& A, const Point& B) { return is_equal(A.x, B.x) && is_equal(A.y, B.y); }
inline bool operator!=(const Point& A, const Point& B) { return !(A == B); }
inline bool operator==(const Vector& a, const Vector& b) { return is_equal(a.x, b.x) && is_equal(a.y, b.y); }
inline bool operator!=(const Vector& a, const Vector& b) { return !(a == b); }
inline bool operator==(const Line& a, const Line& b) {
    ld la = length(normal(a)), lb = length(normal(b));
    if (is_zero(la) || is_zero(lb)) return false;
    ld t = (a.A * b.B - a.B * b.A) / (la * lb);
    if (!is_zero(t)) return false;
    return is_zero((a.A * b.C - b.A * a.C) / (la * lb)) && is_zero((a.B * b.C - b.B * a.C) / (la * lb));
}
inline bool operator!=(const Line& a, const Line& b) { return !(a == b); }
inline bool operator==(const Segment& a, const Segment& b) { return (a.A == b.A && a.B == b.B) || (a.A == b.B && a.B == b.A); }
inline bool operator!=(const Segment& a, const Segment& b) { return !(a == b); }
inline bool operator==(const Circle& a, const Circle& b) { return a.O == b.O && is_equal(a.R, b.R); }
inline bool operator!=(const Circle& a, const Circle& b) { return !(a == b); }

inline bool is_on_line(const Point& A, const Line& a) { if (is_degenerate(a)) return false; return is_zero(dist(A, a)); }
inline bool is_on_segment(const Point& A, const Segment& a) {
    if (is_degenerate(a)) return (A == a.A);
    if (!is_on_line(A, Line(a.A, a.B))) return false;
    return !is_less(A.x, std::min(a.A.x, a.B.x)) && !is_greater(A.x, std::max(a.A.x, a.B.x))
        && !is_less(A.y, std::min(a.A.y, a.B.y)) && !is_greater(A.y, std::max(a.A.y, a.B.y));
}
inline bool is_on_circle(const Point& A, const Circle& c) { return is_equal(dist(A, c.O), c.R); }
inline bool is_inside(const Point& A, const Circle& c) { return is_less(dist(A, c.O), c.R); }
inline bool is_outside(const Point& A, const Circle& c) { return is_greater(dist(A, c.O), c.R); }
inline bool contains(const Circle& a, const Circle& b) { return !is_greater(dist(a.O, b.O), a.R - b.R); }
inline bool is_on_circle(const Circle& c, const Point& A) { return is_on_circle(A, c); }
inline bool is_inside(const Circle& c, const Point& A) { return is_inside(A, c); }
inline bool is_outside(const Circle& c, const Point& A) { return is_outside(A, c); }

inline int intersect(const Line& a, const Line& b, Point& out) {
    ld la = length(normal(a));
    ld lb = length(normal(b));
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
    ld s1 = signed_dist(b.A, a);
    ld s2 = signed_dist(b.B, a);
    if (is_zero(s1) && is_zero(s2)) return -1;
    if (is_zero(s1)) { out = b.A; return 1; }
    if (is_zero(s2)) { out = b.B; return 1; }
    if (sgn(s1) == sgn(s2)) return 0;
    ld t = s1 / (s1 - s2);
    out = lerp(b, t);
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
inline Line normalize(const Line& a) { ld t = length(normal(a)); if (is_zero(t)) throw std::domain_error("Degenerate line"); return Line(a.A / t, a.B / t, a.C / t); }

inline ld angle_orient(const Vector& a, const Vector& b) { return std::atan2(cross(a, b), dot(a, b)); }
inline ld angle(const Vector& a, const Vector& b) { return std::atan2(std::abs(cross(a, b)), dot(a, b)); }
inline ld angle(const Line& a, const Line& b) {
    if (is_degenerate(a) || is_degenerate(b)) throw std::domain_error("Degenerate line");
    Vector u = normal(a), v = normal(b);
    u /= length(u); v /= length(v);
    return std::atan2(std::abs(cross(u, v)), std::abs(dot(u, v)));
}
inline ld angle(const Segment& a, const Segment& b) {
    if (is_degenerate(a) || is_degenerate(b)) throw std::domain_error("Degenerate segment");
    Vector u = a.B - a.A, v = b.B - b.A;
    u /= length(u); v /= length(v);
    return angle(u, v);
}

inline std::istream& operator>>(std::istream& in, Point& A) { return in >> A.x >> A.y; }
inline std::istream& operator>>(std::istream& in, Vector& a) { return in >> a.x >> a.y; }
inline std::ostream& operator<<(std::ostream& out, const Point& A) { return out << "(" << A.x << ", " << A.y << ")"; }
inline std::ostream& operator<<(std::ostream& out, const Vector& a) { return out << "(" << a.x << ", " << a.y << ")"; }
inline std::istream& operator>>(std::istream& in, Line& l) { return in >> l.A >> l.B >> l.C; }
inline std::istream& operator>>(std::istream& in, Segment& s) { return in >> s.A >> s.B; }
inline std::ostream& operator<<(std::ostream& out, const Line& a) { return out << a.A << "x + " << a.B << "y + " << a.C << " = 0"; }
inline std::ostream& operator<<(std::ostream& out, const Segment& s) { return out << "[" << s.A << ", " << s.B << "]"; }
inline std::istream& operator>>(std::istream& in, Circle& c) {
    Point O;
    ld R;
    if (in >> O >> R) {
        if (!is_finite(O) || !is_finite(R) || R < 0) in.setstate(std::ios::failbit);
        else c = Circle(O, R);
    }
    return in;
}
inline std::ostream& operator<<(std::ostream& out, const Circle& c) { return out << c.O << ' ' << c.R; }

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
using geometry::degrees_to_radians;
using geometry::radians_to_degrees;
using geometry::clamp;
using geometry::normalize_angle;
using geometry::is_finite;
using geometry::lerp;

}

}
