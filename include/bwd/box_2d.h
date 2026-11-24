#ifndef BWD_BOX_2D_H
#define BWD_BOX_2D_H
#include <span>
#include "bwd/vec2.h"

namespace bwd
{
    struct Box2D
    {
        Vec2 min;
        Vec2 max;

        Box2D() : min{ 0., 0. }, max{ 0., 0. } { }
        Box2D(std::span<const Vec2> points);
    };
}

#endif // BWD_BOX2D_H