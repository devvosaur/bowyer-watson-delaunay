#ifndef BWD_VEC2_H
#define BWD_VEC2_H
#include <cmath>
namespace bwd
{

struct Vec2
{
    double x;
    double y;

    Vec2 operator+(Vec2 rhs) const { return { x + rhs.x, y + rhs.y}; }
    Vec2 operator-(Vec2 rhs) const { return { x - rhs.x, y - rhs.y}; }
    Vec2 operator*(double k) const { return { x * k, y * k }; }
    Vec2 operator/(double k) const { return { x / k, y / k}; }
    Vec2& operator+=(Vec2 rhs)
    {
        x += rhs.x;
        y += rhs.y;
        return *this;
    }
    Vec2& operator-=(Vec2 rhs) 
    {
        x -= rhs.x;
        y -= rhs.y;
        return *this;
    }
    Vec2& operator*=(double k) 
    { 
        x *= k;
        y *= k;
        return *this;
    }
    Vec2& operator/=(double k)
    { 
        x /= k;
        y /= k;
        return *this;
    }
    Vec2 operator-() const { return { -x, -y }; }

    double dot(Vec2 rhs) const { return x * rhs.x + y * rhs.y; }
    double length_squared() const { return x * x + y * y; } // rewritten dot to avoid copy construction
    double length() const { return std::sqrt(length_squared()); }
    double dist_squared(Vec2 rhs) const { return (rhs - *this).length_squared(); }
    double dist(Vec2 rhs) const { return std::sqrt(dist_squared(rhs)); }
    // in 2d, cross product is the det of a 2x2 matrix
    double cross(Vec2 rhs) const { return x * rhs.y - y * rhs.x; }
};

inline Vec2 operator*(double k, Vec2 v) { return v * k; }
}

#endif // BWD_VEC2_H
