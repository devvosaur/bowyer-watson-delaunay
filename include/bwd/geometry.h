#ifndef BWD_GEOMETRY_H
#define BWD_GEOMETRY_H
#include "bwd/vec2.h"

namespace bwd
{
	enum class IncircleResult : int { OUTSIDE = -1, ON = 0, INSIDE = 1 };

	// at this time, in_circle_test is not robust: i.e. it does not handle float point errors at all
	// check whether d is within the circumcircle for triangle a, b, c. Vertices a, b and c must be provided in the counter-clockwise order
	[[nodiscard]] IncircleResult in_circle_test(Vec2 a, Vec2 b, Vec2 c, Vec2 d);

	// test whether a, b, c are oriented in the CCW order. > 0: CCW, < 0: CW, == 0: collinear
	enum Orient2DResult : int
	{
		CW = -1,
		COLLINEAR = 0,
		CCW = 1
	};
	// at this time, orient2d is not robust: i.e. it does not handle float point errors at all
	[[nodiscard]] Orient2DResult orient2d(Vec2 a, Vec2 b, Vec2 c);
}

#endif // BWD_GEOMETRY_H
