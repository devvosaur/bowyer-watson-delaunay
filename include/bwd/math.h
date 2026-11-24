#ifndef BWD_MATH_H
#define BWD_MATH_H
#include <cstdint>
namespace bwd
{
	uint64_t spread32(uint32_t v);
	uint64_t morton_code(uint32_t x, uint32_t y);
}

#endif // BWD_MATH_H
