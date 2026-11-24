#ifndef BWD_BOWYER_WATSON_MESHER_2D_H
#define BWD_BOWYER_WATSON_MESHER_2D_H
#include <span>
#include <vector>
#include <cstdint>
#include <cassert>
#include "bwd/vec2.h"

namespace bwd
{
    // class that implements the Bowyer-Watson algorithm for Delaunay triangulation in 2D
    class BowyerWatsonMesher2D
    {
    public:
		// triangulate the point cloud points and write the output into out_triangle_indices. out_triangle_indices is a vector of vertex index. Every 3 vertices is a triangle.
        void triangulate(std::span<const Vec2> points, std::vector<uint32_t>& out_triangle_indices);

    private:
		void write_output(std::vector<uint32_t>& out_triangle_indices) const;
		constexpr static uint32_t INDEX_NONE = ~uint32_t(0);
		void reset();
		void init(uint32_t n);
		// triangle from half edge
		static constexpr inline uint32_t triangle_of(uint32_t h) { return h / 3; }
		// get half edge
		static constexpr inline uint32_t h_edge_of(uint32_t t, uint32_t i) { return t * 3 + i; }
		uint32_t h_edge_from(uint32_t t, uint32_t v) const;
		static constexpr inline uint32_t to_local_edge(uint32_t h) { return h % 3; }
		static constexpr inline uint32_t h_next(uint32_t h) { return h + 1 - ((h % 3) == 2) * 3; } // wrap exclusive [3t, 3t + 3)
		static constexpr inline uint32_t h_prev(uint32_t h) { return h - 1 + ((h % 3) == 0) * 3; } // if h == 3t, h-1 would become 3(t-1) + 2. Add 3 to bring it back to 3t + 2
		// test if a triangle is a ghost triangle. Ghost triangles have their 3rd vertex set to INDEX_NONE (the ghost vertex)
		inline bool is_ghost(uint32_t t) const { return triangles[t].vertices[2] == INDEX_NONE; }

		uint32_t vertex_of(uint32_t h) const { return triangles[triangle_of(h)].vertices[to_local_edge(h)]; }

		uint32_t add_triangle(uint32_t a, uint32_t b, uint32_t c);
		void link_half_edges(uint32_t h0, uint32_t h1);
		void unlink_half_edge(uint32_t h);
		// walk from triangle t until we find the triangle that contains p
		uint32_t walk(uint32_t t, Vec2 p) const;
		bool is_bad_triangle(uint32_t t, Vec2 p) const;
		void find_bad_triangles(uint32_t t, Vec2 p, uint32_t stamp_epoch);
		// map vertex to mailbox slot index. The ghost vertex (INDEX_NONE) is mapped to the last mailbox index
		uint32_t mailbox_slot(uint32_t v) const { assert(v == INDEX_NONE || v < src.size()); return v == INDEX_NONE ? static_cast<uint32_t>(src.size()) : v; }
		// update the mailbox slot for vertex v. If the slot is empty, store h. If the slot is not empty, link the stored edge with h and clear the slot.
		void update_mailbox(uint32_t v, uint32_t h);
		// half edges indices for triangle t start at t * 3
		struct Triangle
		{
			uint32_t vertices[3]; // vertices
			uint32_t htwins[3]; // twins for the half edges
			uint32_t stamp; // epoch + bad/good, read/write by walk and flood fill
		};

		struct ItemKey
		{
			uint64_t key;
			uint32_t idx;
			bool operator<(const ItemKey& other) const { return key < other.key; }
		};

		std::vector<ItemKey> insertion_order;
		std::vector<Triangle> triangles;
		std::vector<uint32_t> free_triangles;
		// runtime
		std::span<const Vec2> src;
		std::vector<uint32_t> bad_triangles;
		std::vector<uint32_t> cavity_boundary;
		std::vector<uint32_t> pending_triangles; // walk/flood-fill
		/*
			mailbox for cavity filling that allows O(1) lookup to pending half-edges (via vertex index) that need linking via vertex index at the cost of poor cache locality with unordered vertex indices.
			This is also conveniently easy to clean-up since after handling a pending half-edge it is sufficient to set the entry to INDEX_NONE.

			Practically, if the pending half-edge is INDEX_NONE, this is the first encounter, so we can write the entry into the slot. If the slot is not INDEX_NONE, we can link the half-edges and clear the slot.

			n+1 elements (n = real vertex count. Index n is reserved for the ghost vertex, whose index would be INDEX_NONE).
			idx: vertex idx, value: pending half-edge that we need to link during cavity-filling
		*/
		std::vector<uint32_t> half_edge_mailbox;

		constexpr static uint32_t BAD_TRIANGLE_BIT = uint32_t(1) << 31;
		constexpr static uint32_t STAMP_EPOCH_MASK = ~BAD_TRIANGLE_BIT;
		static bool has_bad_bit(uint32_t stamp) { return (stamp & BAD_TRIANGLE_BIT) != 0; }
		static uint32_t epoch_of(uint32_t stamp) { return stamp & STAMP_EPOCH_MASK; }
    };

}

#endif // BWD_BOWYER_WATSON_MESHER_2D_H
