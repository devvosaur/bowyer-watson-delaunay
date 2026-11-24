#include "bwd/geometry.h"

namespace bwd
{

IncircleResult in_circle_test(Vec2 a, Vec2 b, Vec2 c, Vec2 d)
{
    // https://www.cs.cmu.edu/~quake/robust.html
    Vec2 ad = a - d, bd = b - d, cd = c - d;
    // compact det calculation 
    // cofactoring by dot(p, p) we get dot(p, p) * (q.x * w.y - q.y * w.x), or dot(p, p) * cross(q, w)
    double det = cd.length_squared() * ad.cross(bd)
        + ad.length_squared() * bd.cross(cd)
        + bd.length_squared() * cd.cross(ad)
    ;
    if (det > 0)
    {
        return IncircleResult::INSIDE;
    }
    if (det < 0)
    {
        return IncircleResult::OUTSIDE;
    }
    return IncircleResult::ON; // cocircular
}

Orient2DResult orient2d(Vec2 a, Vec2 b, Vec2 c)
{
	// cross can tell whether the normal is up or down or if they are parallel
	double result = (b - a).cross(c - a);
	if (result > 0.)
	{
		return CCW;
	}
	else if (result < 0.)
	{
		return CW;
	}
	return COLLINEAR;
}

}
