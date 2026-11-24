#include "bwd/bowyer_watson_mesher_2d.h"
#include "bwd/box_2d.h"
#include "bwd/geometry.h"
#include "bwd/math.h"
#include <algorithm>

namespace bwd
{
	
void BowyerWatsonMesher2D::triangulate(std::span<const Vec2> points, std::vector<uint32_t>& out_triangle_indices)
{
	// setup runtime cleanup
	struct RuntimeCleanupScopeGuard
	{
		BowyerWatsonMesher2D* ptr;
		~RuntimeCleanupScopeGuard()
		{
			ptr->src = {};
		}
	};
	RuntimeCleanupScopeGuard scope{ .ptr = this };

	out_triangle_indices.clear();
	src = points;
	assert(src.size() < size_t(INDEX_NONE));
	uint32_t n = static_cast<uint32_t>(src.size());

	init(n);
	if (n < 3)
	{
		return;
	}

	const Box2D bbox{ points };
	const Vec2 box_size = bbox.max - bbox.min;
	assert(box_size.length_squared() > 1e-4);

	for (uint32_t i = 0; i < n; ++i)
	{
		const Vec2 p = src[i] - bbox.min;
		const uint32_t x = uint32_t((p.x / box_size.x) * ~uint32_t(0));
		const uint32_t y = uint32_t((p.y / box_size.y) * ~uint32_t(0));
		insertion_order.emplace_back(morton_code(x, y), i);
	}
	std::sort(insertion_order.begin(), insertion_order.end());

	uint32_t last_triangle = 0; // last added triangle. Used for triangle walking
	// first triangle
	{
		// TODO: handle identical vertices
		uint32_t i = insertion_order[0].idx, j = insertion_order[1].idx, k = insertion_order[2].idx;
		{
			Vec2 a = src[i], b = src[j], c = src[k];
			// test indices
			uint32_t cursor = 2;
			Orient2DResult o2d = orient2d(a, b, c);
			while (cursor + 1 < n && o2d == COLLINEAR)
			{
				// collinear points
				// swap with cursor. This keeps the sequence for all points except the swapped ones:
				// 0, 1, 2, 3, ... swapping 2 and 3 -> 0, 1, 3, 2, 4, ... swapping the new second element(3) and 4: 0, 1, 4, 2, 3, 5, ... 
				std::swap(insertion_order[2], insertion_order[++cursor]);
				// reload and test
				k = insertion_order[2].idx;
				c = src[k];
				o2d = orient2d(a, b, c);
			}
			if (o2d == COLLINEAR)
			{
				// all points are collinear
				return;
			}
			if (o2d == CW)
			{
				std::swap(j, k);
			}
		}
		
		
		uint32_t t_real = add_triangle(i, j, k);
		// ghost triangles
		uint32_t g0 = add_triangle(j, i, INDEX_NONE);
		uint32_t g1 = add_triangle(k, j, INDEX_NONE);
		uint32_t g2 = add_triangle(i, k, INDEX_NONE);
		link_half_edges(h_edge_from(t_real, i), h_edge_from(g0, j));
		link_half_edges(h_edge_from(t_real, j), h_edge_from(g1, k));
		link_half_edges(h_edge_from(t_real, k), h_edge_from(g2, i));
		link_half_edges(h_edge_from(g0, i), h_edge_from(g2, INDEX_NONE));
		link_half_edges(h_edge_from(g0, INDEX_NONE), h_edge_from(g1, j));
		link_half_edges(h_edge_from(g1, INDEX_NONE), h_edge_from(g2, k));

		last_triangle = t_real;
	}


	// start iterating from 3 since the first triangle covers the first 3 points
	for (uint32_t i = 3; i < n; ++i)
	{
		// retrieve the vertex index
		const uint32_t idx = insertion_order[i].idx;
		find_bad_triangles(last_triangle, points[idx], i);
		for (uint32_t h : cavity_boundary)
		{
			unlink_half_edge(h);
		}
		free_triangles.insert(free_triangles.end(), bad_triangles.begin(), bad_triangles.end());

		// fill cavity with new triangles
		for (uint32_t h_boundary : cavity_boundary)
		{
			uint32_t t_boundary = triangle_of(h_boundary);
			uint32_t e_boundary = to_local_edge(h_boundary);
			// do not take a reference to the t_boundary triangle since we are about to call add_triangle()
			// twins should have opposite directions. Mirror edge ends
			const uint32_t v0 = triangles[t_boundary].vertices[(e_boundary + 1) % 3]; // the end of the edge e_boundary is the beginning of the next edge
			const uint32_t v1 = triangles[t_boundary].vertices[e_boundary];
			last_triangle = add_triangle(v0, v1, idx);
			uint32_t hv0 = h_edge_from(last_triangle, v0); // edge that starts at v0
			link_half_edges(h_boundary, hv0);

			update_mailbox(v0, h_prev(hv0)); // hv0 was already linked to the cavity. In this triangle, only h_prev(hv0) touches v0. Register this under v0
			update_mailbox(v1, h_edge_from(last_triangle, v1));
		}
		// TODO: NBDEBUG asserts
	}

	// write output
	write_output(out_triangle_indices);
}


void BowyerWatsonMesher2D::write_output(std::vector<uint32_t>& out_triangle_indices) const
{
	out_triangle_indices.clear();

	uint32_t n_triangles = static_cast<uint32_t>(triangles.size());
	
	if (n_triangles == 0)
	{
		return;
	}
	// in the future, this could be optimized for memory with a quick count of the real triangles
	out_triangle_indices.reserve(n_triangles * 3);

	for (uint32_t i = 0; i < n_triangles; ++i)
	{
		if (!is_ghost(i))
		{
			const Triangle& t = triangles[i];
			out_triangle_indices.insert(out_triangle_indices.end(), t.vertices, t.vertices + 3);
		}
	}
}


void BowyerWatsonMesher2D::update_mailbox(uint32_t v, uint32_t h)
{
	assert(h != INDEX_NONE);
	
	uint32_t mbi = mailbox_slot(v);
	if (half_edge_mailbox[mbi] == INDEX_NONE)
	{
		half_edge_mailbox[mbi] = h;
	}
	else
	{
		assert(h != half_edge_mailbox[mbi]);
		link_half_edges(h, half_edge_mailbox[mbi]);
		half_edge_mailbox[mbi] = INDEX_NONE;
	}
}


void BowyerWatsonMesher2D::reset()
{
	bad_triangles.clear();
	cavity_boundary.clear();
	pending_triangles.clear();
	half_edge_mailbox.clear();
	insertion_order.clear();
	triangles.clear();
	free_triangles.clear();
}

void BowyerWatsonMesher2D::init(uint32_t n)
{
	reset();
	insertion_order.reserve(n);
	triangles.reserve(2 * n);
	free_triangles.reserve(n);

	uint32_t halfn = n >> 1;

	bad_triangles.reserve(halfn);
	cavity_boundary.reserve(halfn);
	pending_triangles.reserve(halfn);

	half_edge_mailbox.reserve(n + 1); // +1 due to the ghost vertex
	half_edge_mailbox.assign(n + 1, INDEX_NONE);
}

uint32_t BowyerWatsonMesher2D::h_edge_from(uint32_t t, uint32_t v) const
{
	const Triangle& s = triangles[t];
	for (uint32_t i = 0; i < 3; ++i)
	{
		if (s.vertices[i] == v)
		{
			return h_edge_of(t, i);
		}
	}
	assert(false);
	return INDEX_NONE;
}

uint32_t BowyerWatsonMesher2D::add_triangle(uint32_t a, uint32_t b, uint32_t c)
{
	assert(a != b && a != c && b != c); // no duplicates
	assert(int(a == INDEX_NONE) + int(b == INDEX_NONE) + int(c == INDEX_NONE) <= 1); // at most 1 ghost vertex
	// move the ghost vertex into the third position
	if (a == INDEX_NONE)
	{
		a = b;
		b = c;
		c = INDEX_NONE;
	}
	else if (b == INDEX_NONE)
	{
		b = a;
		a = c;
		c = INDEX_NONE;
	}

	uint32_t t = INDEX_NONE;
	if (free_triangles.empty())
	{
		t = triangles.size();
		triangles.emplace_back();
	}
	else
	{
		t = free_triangles.back();
		free_triangles.pop_back();
	}

	Triangle& triangle = triangles[t];
	triangle.vertices[0] = a;
	triangle.vertices[1] = b;
	triangle.vertices[2] = c;
	// clear twins
	triangle.htwins[0] = triangle.htwins[1] = triangle.htwins[2] = INDEX_NONE;
	triangle.stamp = 0;
	return t;
}

void BowyerWatsonMesher2D::link_half_edges(uint32_t h0, uint32_t h1)
{
	assert(h0 < triangles.size() * 3 && h1 < triangles.size() * 3);
	uint32_t t0 = triangle_of(h0), t1 = triangle_of(h1);
	uint32_t e0 = to_local_edge(h0), e1 = to_local_edge(h1);
	assert(t0 != t1); // cannot link half edges on the same triangle
	Triangle& s0 = triangles[t0];
	Triangle& s1 = triangles[t1];
	assert(s0.vertices[e0] == s1.vertices[(e1 + 1) % 3] && s1.vertices[e1] == s0.vertices[(e0 + 1) % 3]); // h0 start == h1 end and h1 start == h0 end (i.e. the edge is flipped and the vertices are the same)
	s0.htwins[e0] = h1;
	s1.htwins[e1] = h0;
}

void BowyerWatsonMesher2D::unlink_half_edge(uint32_t h)
{
	uint32_t t = triangle_of(h);
	uint32_t e = to_local_edge(h);
	Triangle& s = triangles[t];
	if (uint32_t other_h = s.htwins[e]; other_h != INDEX_NONE)
	{
		uint32_t other_t = triangle_of(other_h);
		uint32_t other_e = to_local_edge(other_h);
		Triangle& other_s = triangles[other_t];
		assert(other_s.htwins[other_e] == h);
		other_s.htwins[other_e] = INDEX_NONE;
	}
	s.htwins[e] = INDEX_NONE;
}

uint32_t BowyerWatsonMesher2D::walk(uint32_t t, Vec2 p) const
{
	if (is_ghost(t))
	{
		t = triangle_of(triangles[t].htwins[0]); // move to the first real triangle
	}

#ifndef NDEBUG
	uint32_t it = 0;
#endif // NDEBUG
	// move one triangle at a time and towards the first edge that forms a clockwise triangle with p. If all edges are either COLLINEAR or CCW, p is within the triangle
	for(;;)
	{
#ifndef NDEBUG
		assert(it++ < triangles.size()); // too many iterations! Something went wrong!
#endif // NDEBUG
		const Triangle& s = triangles[t];
		

		if (is_ghost(t))
		{
			// first edge is always real since the ghost vertex is always put at index 2 in the triangle
			assert(orient2d(src[s.vertices[0]], src[s.vertices[1]], p) != CW); // if reaching a ghost, this must be bad
			return t;
		}
		
		Vec2 a = src[s.vertices[0]], b = src[s.vertices[1]], c = src[s.vertices[2]];
		
		if (orient2d(a, b, p) == CW)
		{
			assert(s.htwins[0] != INDEX_NONE); // this should always be true due to topology. This check is just for peace of mind
			t = triangle_of(s.htwins[0]);
			continue;
		}
		else if (orient2d(b, c, p) == CW)
		{
			assert(s.htwins[1] != INDEX_NONE);
			t = triangle_of(s.htwins[1]);
			continue;
		}
		else if (orient2d(c, a, p) == CW)
		{
			assert(s.htwins[2] != INDEX_NONE);
			t = triangle_of(s.htwins[2]);
			continue;
		}

		return t;
	}

	assert(false);
	return INDEX_NONE;
}

bool BowyerWatsonMesher2D::is_bad_triangle(uint32_t t, Vec2 p) const
{
	const Triangle& s = triangles[t];

	const Vec2 a = src[s.vertices[0]];
	const Vec2 b = src[s.vertices[1]];
	if (is_ghost(t))
	{
		// first edge is always real since the ghost vertex is always put at index 2 in the triangle
		// the ghost vertex is at "infinity" so we only need to test against one line
		
		Orient2DResult o2d = orient2d(a, b, p);
		if (o2d == COLLINEAR)
		{
			// collinear results need special handling since we need to restrict the check on a segment
			// avoid rounding, comparison only. p is within the segment if it the bounding box of the segment end points
			return p.x >= std::min(a.x, b.x)
				&& p.x <= std::max(a.x, b.x)
				&& p.y >= std::min(a.y, b.y)
				&& p.y <= std::max(a.y, b.y)
			;
		}
		return o2d == CCW; // here o2d is either CCW or CW. CCW is automatically bad for a ghost triangle (i.e. within ghost triangle and no further test needed since the ghost vertex is at infinity)
	}

	const Vec2 c = src[s.vertices[2]];

	// test whether point is in real triangle
	return in_circle_test(a, b, c, p) == IncircleResult::INSIDE;
}

void BowyerWatsonMesher2D::find_bad_triangles(uint32_t t, Vec2 p, uint32_t stamp_epoch)
{
	bad_triangles.clear();
	cavity_boundary.clear();
	pending_triangles.clear();

	// first find a bad triangle starting from the last insertion point
	t = walk(t, p);

	// flood-fill from t
	
	// pending triangle list that contains triangles that must be processed
	pending_triangles.emplace_back(t);

	/*
		algorithm: get a (pending) triangle. If it has already been processed, do nothing and go to the next one.
		Update its stamp with the epoch and the bad bit.
		Store all bad triangles for further processing.
		Analyze the triangle neighbors. If two triangles that have been analyzed during this epoch differ only by the bad triangle bit, this is a cavity boundary. Store the good half edge.
		If the triangle is bad, all of its neighbors must be added to the pending triangle array

	*/
	while (!pending_triangles.empty())
	{
		t = pending_triangles.back();
		pending_triangles.pop_back();
		Triangle& s = triangles[t];
		if (epoch_of(s.stamp) == stamp_epoch)
		{
			// already analyzed
			continue;
		}

		s.stamp = stamp_epoch;
		const bool bad = is_bad_triangle(t, p);
		if (bad)
		{
			s.stamp |= BAD_TRIANGLE_BIT;
			bad_triangles.emplace_back(t);
		}
		
		for (uint32_t e = 0; e < 3; ++e)
		{
			// test against edges
			uint32_t z = triangle_of(s.htwins[e]);
			const Triangle& q = triangles[z];
			if (epoch_of(q.stamp) == stamp_epoch)
			{
				// this is a cavity edge if the stamps in q and s only differ by the BAD_TRIANGLE_BIT. stamp is triangle bit | epoch and epoch matches... full comparison should suffice
				if (q.stamp != s.stamp)
				{
					// get the good triangle half edge
					uint32_t cavity_edge = bad ? s.htwins[e] : h_edge_of(t, e); // s (whose index is t) is bad? get its half edge twin (which is good) since stamps differ only for the bad triangle bit. Otherwise, t is good and we can use its half edge
					cavity_boundary.emplace_back(cavity_edge);
				}
			}
			else if (bad)
			{
				pending_triangles.emplace_back(z);
			}
		}
	}
}

}
