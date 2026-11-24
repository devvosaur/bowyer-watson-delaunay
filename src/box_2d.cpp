#include "bwd/box_2d.h"
#include <cmath>
#include <algorithm>

using namespace bwd;

Box2D::Box2D(std::span<const Vec2> points)
	: Box2D{}
{
	if (!points.empty())
	{
		min = max = points[0];
		for (size_t i = 1, N = points.size(); i < N; ++i)
		{
			Vec2 p = points[i]; // copy locally
			min.x = std::min(min.x, p.x);
			min.y = std::min(min.y, p.y);
			max.x = std::max(max.x, p.x);
			max.y = std::max(max.y, p.y);
		}
	}
}
