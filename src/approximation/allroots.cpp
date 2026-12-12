// All-roots refinement: every result pair r (a root) of a converged component gets
// its own edge set E(r), refined to a fixpoint E(r) := used_alpha(r) & used_beta(r).
// A root stays iff it is derivable on every side inside E(r). Each side is a
// SidePass (side_pass.hpp); a round is one pass per side with 64 * WORDS roots as
// lanes, each lane seeing only its own E(r).
#include "allroots.h"

#include <algorithm>
#include <array>

#include "refine_util.hpp"
#include "side_pass.hpp"

namespace {

using idr::check;
using idr::EdgeIndex;
using idr::Pairs;
using idr::Rows;
using idr::SidePass;
using idr::u64;

constexpr int WORDS = 16;
constexpr std::size_t MAX_STATES = 20000000;

bool build_sides(std::vector<SidePass> &sides, bool escd4, const EdgeIndex &ix) {
	for (const bool alpha : {true, false}) {
		SidePass &s = sides.emplace_back(ix, alpha, escd4 ? 16 : 1);
		s.inside();
		if (s.states() > MAX_STATES) {
			return false;
		}
	}
	return true;
}

void refine_blocks(GrB_Matrix result, std::vector<SidePass> &sides,
				   std::size_t n_edges, const Pairs &cand) {
	const int B = 64 * WORDS, W = WORDS;
	SidePass::Lanes L(W);
	Rows Eb(W, n_edges + 1), Eo(Eb);
	std::vector<std::vector<SidePass::Root>> roots(sides.size());
	std::vector<std::pair<GrB_Index, GrB_Index>> slot(B);
	std::vector<char> occ(B, 0), alive(B, 0);
	std::size_t next = 0;
	int nocc = 0;
	for (;;) {
		// fill free slots while at most half of them are occupied
		if (next < cand.size() && (nocc == 0 || 2 * nocc <= B)) {
			std::array<u64, WORDS> add{};
			for (int r = 0; r < B && next < cand.size(); r++) {
				if (occ[r] == 0) {
					slot[r] = cand[next++];
					occ[r] = 1, nocc++;
					add[r / 64] |= 1ULL << (r % 64);
				}
			}
			Eb.each(n_edges, [&](u64 &x, std::size_t, int w) { x |= add[w]; });
		}
		if (nocc == 0) {
			return;
		}
		for (std::size_t k = 0; k < sides.size(); k++) {
			roots[k].clear();
			for (int r = 0; r < B; r++) {
				const std::int32_t i =
					occ[r] != 0
						? sides[k].find(SidePass::S, slot[r].first, slot[r].second)
						: -1;
				if (i >= 0) {
					roots[k].push_back({i, r});
				}
			}
		}
		Eo = Eb;
		alive = occ;
		for (std::size_t k = 0; k < sides.size(); k++) {
			sides[k].pass(Eb, roots[k], L);
			std::vector<char> hit(B, 0);
			for (const SidePass::Root &r : roots[k]) {
				hit[r.lane] = static_cast<char>(sides[k].derives(L, r));
			}
			for (int r = 0; r < B; r++) {
				alive[r] = static_cast<char>(alive[r] != 0 && hit[r] != 0);
			}
			// Gauss-Seidel: the next side sees it
			Eb.each(n_edges,
					[&](u64 &x, std::size_t e, int w) { x &= L.used[e][w]; });
		}
		// settle dead roots and roots whose edge set did not change
		std::array<u64, WORDS> chg{}, clr{};
		Eb.each(n_edges,
				[&](u64 &x, std::size_t e, int w) { chg[w] |= x ^ Eo[e][w]; });
		for (int r = 0; r < B; r++) {
			if (occ[r] == 0) {
				continue;
			}
			if (alive[r] == 0) {
				check(
					GrB_Matrix_removeElement(result, slot[r].first, slot[r].second));
			} else if (((chg[r / 64] >> (r % 64)) & 1) != 0) {
				continue;
			}
			occ[r] = 0, nocc--, clr[r / 64] |= 1ULL << (r % 64);
		}
		Eb.each(n_edges, [&](u64 &x, std::size_t, int w) { x &= ~clr[w]; });
	}
}

void refine(GrB_Matrix result, const IdrGraph *g, bool escd4) {
	// candidates: off-diagonal pairs not proven by Dyck over both kinds
	GrB_Matrix m = nullptr;
	check(idr_get_under_approx(&m, g, false));
	const idr::Matrix proven(m);
	check(GrB_Matrix_new(&m, GrB_BOOL, g->n, g->n));
	const idr::Matrix open(m);
	check(GrB_Matrix_apply(m, proven.get(), nullptr, GrB_IDENTITY_BOOL, result,
						   GrB_DESC_RSC));
	Pairs cand = idr::tuples(m);
	std::erase_if(cand, [](const auto &p) { return p.first == p.second; });
	const EdgeIndex ix(g);
	std::vector<SidePass> sides;
	sides.reserve(2);
	if (!cand.empty() && build_sides(sides, escd4, ix)) {
		refine_blocks(result, sides, ix.edges.size(), cand);
	}
}

} // namespace

extern "C" GrB_Info allroots_refine_converged(GrB_Matrix result, const IdrGraph *g,
											  bool tree_automata) {
	return idr::guard(GrB_SUCCESS, [&] { refine(result, g, tree_automata); });
}
