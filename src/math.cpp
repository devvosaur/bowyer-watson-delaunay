#include "bwd/math.h"

namespace bwd
{
uint64_t spread32(uint32_t v)
{
	uint64_t r = v;
	// spread bits so that we place a 0 between each source pair
	/**
	* the idea with fewer bits: 4 bits (XYWZ). Output is 8 bits
	* assume x = XYWZ
	* LEFT SHIFT by 2, OR with the original value and then clear the two bits in the middle:
	* in bits,
	* (00XYWZ00 | 0000XYWZ) & 00110011
	* then LEFT SHIFT by 1, OR with previous result and clear every other bit
	* (0XY00WZ0 | 00XY00WZ) & 01010101
	* result = 0X0Y0W0Z
	* extent to 32 bits (i.e. first shift is 16 (or 32/2)
	*/
	r = (r | (r << 16)) & 0x0000FFFF0000FFFFULL; // alternating blocks of zeros and ones. Each block is 16 bits
	r = (r | (r << 8)) & 0x00FF00FF00FF00FFULL; // as above, but with 8-bit blocks
	r = (r | (r << 4)) & 0x0F0F0F0F0F0F0F0FULL; // each block is 4 bits
	r = (r | (r << 2)) & 0x3333333333333333ULL; // each block is 2 bits
	r = (r | (r << 1)) & 0x5555555555555555ULL; // each block is 1 bit
	return r;
}
uint64_t morton_code(uint32_t x, uint32_t y)
{
	// spread x and y. Shift y by 1 bit and OR the results
	return spread32(x) | (spread32(y) << 1);
}
}

