// The alpha / beta step of mutual refinement on the escd4 side pass: one lane for
// all pairs, over all edges.
#include "side_step.h"

#include <algorithm>

#include "parity_hull.h"
#include "refine_util.hpp"
#include "side_pass.hpp"

using idr::check;
using idr::EdgeIndex;
using idr::Pairs;
using idr::Rows;
using idr::SidePass;
using idr::u64;

extern "C" GrB_Info side_pass_step(const IdrGraph *g, bool alpha, bool hull,
								   std::int64_t terms, GrB_Matrix *reach,
								   GrB_Matrix *edges) {
	*reach = nullptr;
	return idr::guard(GrB_OUT_OF_MEMORY, [&] {
		const EdgeIndex ix(g);
		SidePass p(ix, alpha);
		idr::Matrix r = idr::pair_matrix(p.inside(), g->n);
		if (hull) {
			bool restricted = false;
			check(parity_hull_restrict(r.get(), g, alpha ? 0 : 1, &restricted));
		}
		std::vector<SidePass::Root> roots;
		for (const auto &[u, v] : idr::tuples(r.get())) {
			roots.push_back({p.find(SidePass::S, u, v), 0});
		}
		const std::size_t ne = ix.edges.size();
		Rows E(1, ne);
		E.each(ne, [](u64 &x, std::size_t, int) { x = ~0ULL; });
		SidePass::Lanes L(1);
		p.pass(E, roots, L);
		const std::int64_t np = g->n_par, nb = g->n_bra;
		const std::int64_t base[] = {0, np, 2 * np, 2 * np + nb, 2 * np + 2 * nb};
		std::vector<Pairs> per(terms);
		for (std::size_t e = 0; e < ne; e++) {
			if (L.used.bit(e, 0)) {
				const idr::Edge &ed = ix.edges[e];
				per[base[ed.kind] + ed.lab].emplace_back(ed.a, ed.b);
			}
		}
		for (std::size_t t = 0; t < per.size(); t++) {
			edges[t] = idr::pair_matrix(per[t], g->n).release();
		}
		*reach = r.release();
	});
}
