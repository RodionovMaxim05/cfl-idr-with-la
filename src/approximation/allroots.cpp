// All-roots refinement: every result pair r (a root) of a converged component gets
// its own edge set E(r), refined to a fixpoint E(r) := used_alpha(r) & used_beta(r).
// A root stays iff it is derivable on every side inside E(r). Each side is a Dyck
// grammar of one kind running a tree automaton over the other kind. Items and rules
// are found once per side by a closure; each round is a bottom-up (D) and a top-down
// (context, used edges) bitset pass over them, 64 * W roots at a time.
#include "allroots.h"

#include <algorithm>
#include <array>
#include <span>

#include "grammar/tree_automaton.hpp"
#include "refine_util.hpp"

namespace {

using idr::Adjacency;
using idr::check;
using idr::Csr;
using idr::EdgeIndex;
using idr::KeyTable;
using idr::Rows;
using idr::TreeAutomaton;
using idr::u64;
using Pairs = std::vector<std::pair<GrB_Index, GrB_Index>>;

constexpr int WORDS = 16;
constexpr std::int64_t MAX_ITEMS = 20000000;

struct Rule {
	std::int32_t h, a, b, e1, e2;
};

struct Side {
	TreeAutomaton t;
	GrB_Index n = 0;
	KeyTable tab;
	struct Item {
		std::int32_t x, y, q;
		bool is_t;
	};
	std::vector<Item> items;
	std::vector<Rule> rules;
	std::vector<std::int32_t> base;
	std::vector<std::int32_t> icomp, rcomp;
	std::vector<char> cyc;
	Csr by_head, by_body; // rules by item

	[[nodiscard]] std::int32_t ni() const {
		return static_cast<std::int32_t>(items.size());
	}
	[[nodiscard]] std::int64_t nr() const {
		return static_cast<std::int64_t>(rules.size());
	}
	[[nodiscard]] u64 key(bool is_t_item, GrB_Index x, GrB_Index y, int q) const {
		return ((((u64)x * n + y) * (u64)t.n + (u64)q) << 1 | (u64)is_t_item) + 1;
	}
	std::int32_t item(std::vector<std::int32_t> &work, bool is_t_item, GrB_Index x,
					  GrB_Index y, int q) {
		const u64 k = key(is_t_item, x, y, q);
		std::int32_t i = tab.find(k);
		if (i < 0) {
			i = ni();
			tab.put(k, i);
			work.push_back(i);
			items.push_back({static_cast<std::int32_t>(x),
							 static_cast<std::int32_t>(y), q, is_t_item});
		}
		return i;
	}
	template <class Add> void bodies(std::int64_t k, Add add) const {
		const Rule &r = rules[k];
		if (r.a >= 0) {
			add(r.a);
		}
		if (r.b >= 0 && r.b != r.a) {
			add(r.b);
		}
	}
};

bool closure(Side &s, const EdgeIndex &ix, bool alpha, std::int64_t max_items) {
	const TreeAutomaton &t = s.t;
	const auto k = idr::side_kinds(alpha);
	const auto &E = ix.edges;
	std::vector<std::int32_t> work;
	Adjacency s_out(s.n), t_in(s.n);
	auto rule = [&](bool is_t, GrB_Index x, GrB_Index y, int q, std::int32_t a,
					std::int32_t b, std::int32_t e1, std::int32_t e2) {
		s.rules.push_back({s.item(work, is_t, x, y, q), a, b, e1, e2});
	};
	s.base.resize(s.n);
	for (GrB_Index x = 0; x < s.n; x++) {
		s.base[x] = s.item(work, false, x, x, t.id);
	}
	for (std::int32_t e = 0; e < static_cast<std::int32_t>(E.size()); e++) {
		const idr::Edge &ed = E[e];
		if (ed.kind == idr::NORMAL) {
			rule(true, ed.a, ed.b, t.id, -1, -1, e, -1);
		} else if (ed.kind == k.free_open || ed.kind == k.free_close) {
			const auto &leaf = ed.kind == k.free_open ? t.open : t.close;
			rule(true, ed.a, ed.b, leaf[ed.lab], -1, -1, e, -1);
		}
	}
	for (std::size_t h = 0; h < work.size(); h++) {
		if (s.ni() > max_items) {
			return false;
		}
		const std::int32_t i = work[h];
		const auto [x, y, q, is_t] = s.items[i];
		if (is_t) {
			t_in[y].push_back(i);
			for (const std::int32_t j : s_out[y]) {
				for (int r : t.combine(q, s.items[j].q)) {
					rule(false, x, s.items[j].y, r, i, j, -1, -1);
				}
			}
			continue;
		}
		s_out[x].push_back(i);
		for (const std::int32_t j : t_in[x]) {
			for (int r : t.combine(s.items[j].q, q)) {
				rule(false, s.items[j].x, y, r, j, i, -1, -1);
			}
		}
		auto wrap = [&](idr::EdgeKind ko, idr::EdgeKind kc, int state) {
			ix.pairs(ko, kc, x, y, [&](std::int32_t o, std::int32_t c) {
				rule(true, E[o].a, E[c].b, state, i, -1, o, c);
			});
		};
		wrap(k.exact_open, k.exact_close, t.cross[q]);
		if (t.nested && t.final[q] != 0) {
			wrap(k.free_open, k.free_close, t.id);
		}
	}
	return true;
}

void order(Side &s) {
	const std::int32_t ni = s.ni();
	const std::int64_t nr = s.nr();
	const Csr succ(ni, nr, [&](std::int64_t k, auto key) { s.bodies(k, key); });
	std::vector<std::int32_t> idx(ni, -1), low(ni), stk, cs;
	std::vector<std::int64_t> it(ni);
	std::vector<char> on(ni, 0);
	s.icomp.assign(ni, 0);
	std::int32_t counter = 0, nc = 0;
	auto open = [&](std::int32_t v) {
		idx[v] = low[v] = counter++, stk.push_back(v), on[v] = 1,
		it[v] = succ.off[v];
		cs.push_back(v);
	};
	for (std::int32_t root = 0; root < ni; root++) {
		if (idx[root] >= 0) {
			continue;
		}
		open(root);
		while (!cs.empty()) {
			const std::int32_t v = cs.back();
			if (it[v] < succ.off[v + 1]) {
				const std::int32_t w = s.rules[succ.item[it[v]++]].h;
				if (idx[w] < 0) {
					open(w);
				} else if (on[w] != 0 && idx[w] < low[v]) {
					low[v] = idx[w];
				}
				continue;
			}
			cs.pop_back();
			if (!cs.empty() && low[v] < low[cs.back()]) {
				low[cs.back()] = low[v];
			}
			if (low[v] == idx[v]) {
				std::int32_t w = 0;
				do {
					w = stk.back(), stk.pop_back(), on[w] = 0, s.icomp[w] = nc;
				} while (w != v);
				nc++;
			}
		}
	}
	for (std::int32_t &c : s.icomp) {
		c = nc - 1 - c; // Tarjan emits heads first: reverse for bottom-up
	}
	auto comp = [&](std::int64_t k) { return s.icomp[s.rules[k].h]; };
	const Csr by_comp(nc, nr, [&](std::int64_t k, auto key) { key(comp(k)); });
	s.cyc.assign(nc, 0);
	for (std::int64_t k = 0; k < nr; k++) {
		s.bodies(k, [&](std::int32_t b) {
			if (s.icomp[b] == comp(k)) {
				s.cyc[comp(k)] = 1;
			}
		});
	}
	std::vector<Rule> sorted(nr);
	s.rcomp.resize(nr);
	for (std::int64_t p = 0; p < nr; p++) {
		sorted[p] = s.rules[by_comp.item[p]];
		s.rcomp[p] = s.icomp[sorted[p].h];
	}
	s.rules.swap(sorted);
	s.by_head = Csr(ni, nr, [&](std::int64_t k, auto key) { key(s.rules[k].h); });
	s.by_body = Csr(ni, nr, [&](std::int64_t k, auto key) { s.bodies(k, key); });
}

struct Active {
	std::vector<std::int32_t> act;
	std::vector<char> useful, on;
	void sync(std::int64_t nr) {
		std::fill(on.begin(), on.begin() + nr, 0);
		for (std::int32_t k : act) {
			on[k] = 1;
		}
	}
};

using RootItems = std::vector<std::vector<std::int32_t>>;

// active rules = rules whose head is reachable top-down from the block's root items
void cone(const Side &s, Active &a, const RootItems &roots,
		  const std::vector<char> &occ, std::vector<char> &mark,
		  std::vector<std::int32_t> &queue) {
	std::fill(mark.begin(), mark.begin() + s.ni(), 0);
	queue.clear();
	auto visit = [&](std::int32_t i) {
		if (i >= 0 && mark[i] == 0) {
			mark[i] = 1, queue.push_back(i);
		}
	};
	for (std::size_t r = 0; r < occ.size(); r++) {
		if (occ[r] != 0) {
			std::for_each(roots[r].begin(), roots[r].end(), visit);
		}
	}
	for (std::size_t qh = 0; qh < queue.size(); qh++) {
		for (std::int32_t k : s.by_head.of(queue[qh])) {
			visit(s.rules[k].a), visit(s.rules[k].b);
		}
	}
	a.act.clear();
	for (std::int64_t k = 0; k < s.nr(); k++) {
		if (mark[s.rules[k].h] != 0) {
			a.act.push_back(static_cast<std::int32_t>(k));
		}
	}
}

// Bitset passes of one block, W words (64 * W roots) per item and per edge.
class Block {
  public:
	Block(int words, std::int32_t max_items, std::size_t n_edges)
		: W(words), D(W, max_items), C(W, max_items), used(W, n_edges),
		  delta(W, max_items + 1), wq(max_items + 1), inq(max_items + 1, 0) {}

	const int W;
	Rows D, C, used;

	// one side: D bottom-up, then C and used top-down, SCC by SCC (semi-naive inside
	// cyclic SCCs); rules that gave no root anything are dropped from `a`
	void run(const Side &s, Active &a, const Rows &Eb, const RootItems &roots,
			 const std::vector<char> &occ) {
		D.zero(s.ni()), C.zero(s.ni()), used.zero();
		for (std::int32_t b : s.base) {
			std::fill_n(D[b], W, ~0ULL);
		}
		bottom_up(s, a, Eb);
		for (std::size_t r = 0; r < occ.size(); r++) {
			for (std::int32_t i : roots[r]) {
				if (occ[r] != 0 && i >= 0 && D.bit(i, static_cast<int>(r))) {
					C.set(i, static_cast<int>(r));
				}
			}
		}
		for (std::int32_t k : a.act) {
			a.useful[k] = 0;
		}
		top_down(s, a, Eb);
		std::erase_if(a.act, [&](std::int32_t k) { return a.useful[k] == 0; });
		a.sync(s.nr());
	}

  private:
	Rows delta;
	std::vector<std::int32_t> wq;
	std::vector<char> inq;
	std::array<u64, 64> tmp{}, nw{};

	void or_into(u64 *d, const u64 *x) const {
		for (int w = 0; w < W; w++) {
			d[w] |= x[w];
		}
	}
	bool and_into(const u64 *a, const u64 *b, const u64 *c = nullptr,
				  const u64 *d = nullptr) {
		u64 any = 0;
		for (int w = 0; w < W; w++) {
			tmp[w] = a[w] & b[w] & (c != nullptr ? c[w] : ~0ULL) &
					 (d != nullptr ? d[w] : ~0ULL);
			any |= tmp[w];
		}
		return any != 0;
	}
	bool add_new(u64 *d, const u64 *x) {
		u64 any = 0;
		for (int w = 0; w < W; w++) {
			nw[w] = x[w] & ~d[w], any |= nw[w];
		}
		if (any == 0) {
			return false;
		}
		for (int w = 0; w < W; w++) {
			d[w] |= nw[w];
		}
		return true;
	}

	std::size_t qh = 0, qt = 0;
	void push(const Side &s, std::int32_t i) {
		if (inq[i] == 0) {
			inq[i] = 1, wq[qt] = i;
			qt = qt == static_cast<std::size_t>(s.ni()) ? 0 : qt + 1;
		}
	}
	void push_new(const Side &s, std::int32_t i) {
		or_into(delta[i], nw.data());
		push(s, i);
	}
	std::int32_t pop(const Side &s, u64 *d) {
		const std::int32_t i = wq[qh];
		qh = qh == static_cast<std::size_t>(s.ni()) ? 0 : qh + 1;
		inq[i] = 0;
		std::copy_n(delta[i], W, d);
		std::fill_n(delta[i], W, 0);
		return i;
	}
	void seed(const Side &s, const Active &a, std::int64_t i, std::int64_t j,
			  const Rows &bits) {
		qh = qt = 0;
		for (std::int64_t k = i; k < j; k++) {
			const std::int32_t h = s.rules[a.act[k]].h;
			const u64 *bh = bits[h];
			if (std::any_of(bh, bh + W, [](u64 v) { return v != 0; }) &&
				inq[h] == 0) {
				std::copy_n(bh, W, delta[h]);
				push(s, h);
			}
		}
	}

	void bottom_up(const Side &s, const Active &a, const Rows &Eb) {
		const auto nact = static_cast<std::int64_t>(a.act.size());
		for (std::int64_t i = 0; i < nact;) {
			const std::int32_t c = s.rcomp[a.act[i]];
			std::int64_t j = i;
			while (j < nact && s.rcomp[a.act[j]] == c) {
				j++;
			}
			for (std::int64_t k = i; k < j; k++) {
				const Rule &r = s.rules[a.act[k]];
				if (r.a < 0) {
					or_into(D[r.h], Eb[r.e1]);
				} else if (r.b >= 0 ? and_into(D[r.a], D[r.b])
									: and_into(D[r.a], Eb[r.e1], Eb[r.e2])) {
					or_into(D[r.h], tmp.data());
				}
			}
			if (s.cyc[c] != 0) {
				seed(s, a, i, j, D);
				std::array<u64, 64> d{};
				while (qh != qt) {
					const std::int32_t it = pop(s, d.data());
					for (std::int32_t k : s.by_body.of(it)) {
						if (s.rcomp[k] != c || a.on[k] == 0) {
							continue;
						}
						const Rule &r = s.rules[k];
						const bool hit =
							r.b >= 0 ? and_into(d.data(), D[r.a == it ? r.b : r.a])
									 : and_into(d.data(), Eb[r.e1], Eb[r.e2]);
						if (hit && add_new(D[r.h], tmp.data())) {
							push_new(s, r.h);
						}
					}
				}
			}
			i = j;
		}
	}

	void td_rule(const Side &s, Active &a, const Rows &Eb, std::int32_t k,
				 const u64 *ctx, std::int32_t queue_c) {
		const Rule &r = s.rules[k];
		bool hit = false;
		if (r.a < 0) {
			hit = and_into(ctx, Eb[r.e1]);
		} else if (r.b >= 0) {
			hit = and_into(ctx, D[r.a], D[r.b]);
		} else {
			hit = and_into(ctx, D[r.a], Eb[r.e1], Eb[r.e2]);
		}
		if (!hit) {
			return;
		}
		a.useful[k] = 1;
		s.bodies(k, [&](std::int32_t x) {
			if (add_new(C[x], tmp.data()) && queue_c >= 0 && s.icomp[x] == queue_c) {
				push_new(s, x);
			}
		});
		if (r.b < 0) {
			or_into(used[r.e1], tmp.data());
			if (r.e2 >= 0) {
				or_into(used[r.e2], tmp.data());
			}
		}
	}

	void top_down(const Side &s, Active &a, const Rows &Eb) {
		for (auto j = static_cast<std::int64_t>(a.act.size()); j > 0;) {
			const std::int32_t c = s.rcomp[a.act[j - 1]];
			std::int64_t i = j;
			while (i > 0 && s.rcomp[a.act[i - 1]] == c) {
				i--;
			}
			for (std::int64_t k = j - 1; k >= i; k--) {
				td_rule(s, a, Eb, a.act[k], C[s.rules[a.act[k]].h], -1);
			}
			if (s.cyc[c] != 0) {
				seed(s, a, i, j, C);
				std::array<u64, 64> d{};
				while (qh != qt) {
					const std::int32_t it = pop(s, d.data());
					for (std::int32_t k : s.by_head.of(it)) {
						if (a.on[k] != 0) {
							td_rule(s, a, Eb, k, d.data(), c);
						}
					}
				}
			}
			j = i;
		}
	}
};

using Make = TreeAutomaton (*)(int m);

bool build_sides(std::vector<Side> &sides, std::span<const Make> automata,
				 const IdrGraph *g, const EdgeIndex &ix) {
	for (const Make make : automata) {
		for (const bool alpha : {true, false}) {
			Side &s = sides.emplace_back();
			s.t = make(static_cast<int>(alpha ? g->n_bra : g->n_par));
			s.n = g->n;
			if (!closure(s, ix, alpha, MAX_ITEMS)) {
				return false;
			}
			order(s);
		}
	}
	return true;
}

void refine_blocks(GrB_Matrix result, std::vector<Side> &sides, std::size_t n_edges,
				   const Pairs &cand) {
	const int B = 64 * WORDS, W = WORDS;
	std::int32_t maxi = 0;
	for (const Side &s : sides) {
		maxi = std::max(maxi, s.ni());
	}
	Block blk(W, maxi, n_edges);
	Rows Eb(W, n_edges + 1), Eo(Eb);
	std::vector<RootItems> roots;
	std::vector<Active> act(sides.size());
	for (std::size_t k = 0; k < sides.size(); k++) {
		roots.emplace_back(B, std::vector<std::int32_t>(sides[k].t.n, -1));
		act[k].useful.assign(sides[k].nr() + 1, 0);
		act[k].on.assign(sides[k].nr() + 1, 0);
	}
	std::vector<std::pair<GrB_Index, GrB_Index>> slot(B);
	std::vector<char> occ(B, 0), alive(B, 0), mark(maxi + 1, 0);
	std::vector<std::int32_t> queue;
	std::size_t next = 0;
	int nocc = 0;
	for (;;) {
		// fill free slots while at most half of them are occupied
		if (next < cand.size() && (nocc == 0 || 2 * nocc <= B)) {
			std::array<u64, 64> add{};
			for (int r = 0; r < B && next < cand.size(); r++) {
				if (occ[r] != 0) {
					continue;
				}
				const auto [u, v] = slot[r] = cand[next++];
				occ[r] = 1, nocc++;
				add[r / 64] |= 1ULL << (r % 64);
				for (std::size_t k = 0; k < sides.size(); k++) {
					const Side &s = sides[k];
					for (int q = 0; q < s.t.n; q++) {
						roots[k][r][q] = s.t.final[q] != 0
											 ? s.tab.find(s.key(false, u, v, q))
											 : -1;
					}
				}
			}
			Eb.each(n_edges, [&](u64 &x, std::size_t, int w) { x |= add[w]; });
			for (std::size_t k = 0; k < sides.size(); k++) {
				cone(sides[k], act[k], roots[k], occ, mark, queue);
				act[k].sync(sides[k].nr());
			}
		}
		if (nocc == 0) {
			return;
		}
		Eo = Eb;
		alive = occ;
		for (std::size_t k = 0; k < sides.size(); k++) {
			blk.run(sides[k], act[k], Eb, roots[k], occ);
			for (int r = 0; r < B; r++) {
				alive[r] = static_cast<char>(
					alive[r] != 0 &&
					std::any_of(
						roots[k][r].begin(), roots[k][r].end(),
						[&](std::int32_t i) { return i >= 0 && blk.D.bit(i, r); }));
			}
			// Gauss-Seidel: the next side sees it
			Eb.each(n_edges,
					[&](u64 &x, std::size_t e, int w) { x &= blk.used[e][w]; });
		}
		// settle dead roots and roots whose edge set did not change
		std::array<u64, 64> chg{}, clr{};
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

void refine(GrB_Matrix result, const IdrGraph *g, std::span<const Make> automata) {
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
	std::vector<Side> sides;
	if (!cand.empty() && build_sides(sides, automata, g, ix)) {
		refine_blocks(result, sides, ix.edges.size(), cand);
	}
}

} // namespace

extern "C" GrB_Info allroots_refine_converged(GrB_Matrix result, const IdrGraph *g,
											  bool tree_automata) {
	return idr::guard(GrB_SUCCESS, [&] {
		// the cheap pass first: the strong one then sees fewer roots
		static constexpr std::array<Make, 1> plain = {idr::any};
		static constexpr std::array<Make, 3> automata = {
			idr::escd4, [](int m) { return product(idr::par(2, m), idr::end(m)); },
			idr::cnt};
		refine(result, g, plain);
		if (tree_automata) {
			refine(result, g, automata);
		}
	});
}
