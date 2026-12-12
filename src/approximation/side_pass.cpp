// The state rules and the side pass (see side_pass.hpp).
#include "side_pass.hpp"

#include <algorithm>
#include <bit>

namespace idr {
namespace {

u64 bit(int q) { return 1ULL << q; }

template <class F> void each(u64 m, F f) {
	for (; m != 0; m &= m - 1) {
		f(std::countr_zero(m));
	}
}

// escd4: a state is (closes, opens), the loose free letters on each side of a
// piece: E none, U none crossed, XU innermost uncrossed, X innermost maybe crossed.
// A loose pair must cross an exact pair, so two uncrossed innermost partners give
// no state.
enum : std::uint8_t { E, U, XU, X };

bool uncrossed(int v) { return v == U || v == XU; }

int join(int x, int y, int inner) {
	if (x == E || y == E) {
		return x == E ? y : x;
	}
	if (x == U && y == U) {
		return U;
	}
	return uncrossed(inner) ? XU : X;
}

u64 escd4_combine(int a, int b) {
	const int c1 = a / 4, o1 = a % 4, c2 = b / 4, o2 = b % 4;
	u64 m = 0;
	auto add = [&](int c, int o) { m |= bit(c * 4 + o); };
	if (o1 == E || c2 == E) {
		add(join(c1, c2, c1 != E ? c1 : c2), join(o1, o2, o2 != E ? o2 : o1));
		return m;
	}
	if (uncrossed(o1) && uncrossed(c2)) {
		return 0;
	}
	add(c1, o2);
	// leftover letters: uncrossed if that side is U, else U or X
	for (int f : {U, X}) {
		if (f == U || o1 != U) {
			add(c1, join(f, o2, o2 != E ? o2 : f));
		}
		if (f == U || c2 != U) {
			add(join(c1, f, c1 != E ? c1 : f), o2);
		}
	}
	return m;
}

} // namespace

States::States(int n) : n(n) {
	if (n == 1) {
		letter[0][0] = letter[0][1] = letter[1][0] = letter[1][1] = 1;
		comb[0] = wrap[1][0] = 1;
		return;
	}
	const int p = n / 16; // a state is escd4 * p + the parity bits
	for (int l = 0; l < 2; l++) {
		const int par = p == 4 ? 1 << l : 0;
		letter[0][l] = bit((E * 4 + U) * p + par);
		letter[1][l] = bit((U * 4 + E) * p + par);
	}
	for (int a = 0; a < n; a++) {
		for (int b = 0; b < n; b++) {
			each(escd4_combine(a / p, b / p), [&](int e) {
				comb[a * n + b] |= bit(e * p + ((a % p) ^ (b % p)));
			});
		}
		const int e = a / p;
		wrap[1][a] =
			bit(((e / 4 != E ? X : E) * 4 + (e % 4 != E ? X : E)) * p + a % p);
	}
	wrap[0][0] = 1; // a free pair only around a final S
}

// a root's lanes that derive it in the final state 0
bool SidePass::derives(const Lanes &L, const Root &r) const {
	return (mask(S, r.item) & 1) != 0 && L.D.bit(row(S, r.item, 0), r.lane);
}

// the items and their states; returns the off-diagonal pairs with a final state
Pairs SidePass::inside() {
	for (GrB_Index x = 0; x < ix_.n(); x++) {
		add(S, x, x, bit(0));
	}
	for (const Edge &e : ix_.edges) {
		add(T, e.a, e.b, leaf(e));
	}
	while (!queue_.empty()) {
		const auto [s, id] = pop();
		const auto [x, y] = items_[s][id];
		const u64 v = in_[s][id];
		if (s == T) {
			for (std::size_t t = 0, len = sout_[y].size(); t < len; t++) {
				const std::int32_t j = sout_[y][t];
				add(S, x, items_[S][j].y, combine(v, in_[S][j]));
			}
			continue;
		}
		for (std::size_t t = 0, len = tin_[x].size(); t < len; t++) {
			const std::int32_t j = tin_[x][t];
			add(S, items_[T][j].x, y, combine(in_[T][j], v));
		}
		wrap(x, y, [&](std::int32_t o, std::int32_t c, bool exact) {
			u64 m = 0;
			each(v, [&](int q) { m |= st_.wrap[exact][q]; });
			add(T, ix_.edges[o].a, ix_.edges[c].b, m);
		});
	}
	total_ = 0;
	for (const Sym s : {S, T}) {
		off_[s].resize(items_[s].size());
		for (std::size_t i = 0; i < items_[s].size(); i++) {
			off_[s][i] = total_;
			total_ += std::popcount(in_[s][i]);
		}
	}
	Pairs out;
	for (std::size_t i = 0; i < items_[S].size(); i++) {
		const auto [x, y] = items_[S][i];
		if (x != y && (in_[S][i] & 1) != 0) {
			out.emplace_back(x, y);
		}
	}
	return out;
}

// D bottom-up, then C and used top-down from the roots
void SidePass::pass(const Rows &E, const std::vector<Root> &roots, Lanes &L) {
	W = E.words();
	for (Rows *r : {&L.D, &L.C, &L.delta}) {
		r->resize(std::max(r->size(), total_));
		r->zero(total_);
	}
	L.used.resize(ix_.edges.size());
	L.used.zero();
	std::vector<u64> ones(W, ~0ULL);
	cone(roots);
	for (GrB_Index x = 0; x < ix_.n(); x++) {
		grow(L.D, L, S, find(S, x, x), 0, ones.data());
	}
	for (std::size_t e = 0; e < ix_.edges.size(); e++) {
		if (const u64 m = leaf(ix_.edges[e]); m != 0) {
			const Edge &ed = ix_.edges[e];
			grow(L.D, L, T, find(T, ed.a, ed.b), std::countr_zero(m), E[e]);
		}
	}
	drain(L, [&](Sym s, std::int32_t id, const u64 *d) { up(E, L, s, id, d); });
	for (const Root &r : roots) {
		std::fill_n(tmp_.data(), W, 0);
		tmp_[r.lane / 64] = 1ULL << (r.lane % 64);
		if ((mask(S, r.item) & 1) != 0) {
			and_into(lane_.data(), tmp_.data(), L.D[row(S, r.item, 0)]);
			grow(L.C, L, S, r.item, 0, lane_.data());
		}
	}
	drain(L, [&](Sym s, std::int32_t id, const u64 *d) { down(E, L, s, id, d); });
}

std::size_t SidePass::row(Sym s, std::int32_t id, int q) const {
	return off_[s][id] + std::popcount(in_[s][id] & (bit(q) - 1));
}

u64 SidePass::leaf(const Edge &e) const {
	if (e.kind == NORMAL) {
		return bit(0);
	}
	if (e.kind == k_.free_open || e.kind == k_.free_close) {
		return st_.letter[e.kind == k_.free_close ? 1 : 0][e.lab % 2];
	}
	return 0;
}

u64 SidePass::combine(u64 a, u64 b) const {
	u64 r = 0;
	each(a, [&](int x) { each(b, [&](int y) { r |= st_.comb[x * st_.n + y]; }); });
	return r;
}

// the exact and free pairs around S(x, y) (o -> x, y -> c), or inside T(x, y)
template <class F>
void SidePass::wrap(std::int32_t x, std::int32_t y, F f, bool around) const {
	for (const bool exact : {true, false}) {
		ix_.pairs(
			exact ? k_.exact_open : k_.free_open,
			exact ? k_.exact_close : k_.free_close, x, y,
			[&](std::int32_t o, std::int32_t c) { f(o, c, exact); }, around);
	}
}

std::pair<SidePass::Sym, std::int32_t> SidePass::pop() {
	const auto p = queue_.front();
	queue_.pop_front();
	queued_[p.first][p.second] = 0;
	return p;
}

void SidePass::push(Sym s, std::int32_t id) {
	if (queued_[s][id] == 0) {
		queued_[s][id] = 1;
		queue_.emplace_back(s, id);
	}
}

void SidePass::add(Sym s, GrB_Index x, GrB_Index y, u64 m) {
	if (m == 0) {
		return;
	}
	std::int32_t id = find(s, x, y);
	if (id < 0) {
		id = static_cast<std::int32_t>(items_[s].size());
		items_[s].push_back(
			{static_cast<std::int32_t>(x), static_cast<std::int32_t>(y)});
		in_[s].push_back(0);
		queued_[s].push_back(0);
		keys_[s].put(x * ix_.n() + y, id);
		(s == S ? sout_[x] : tin_[y]).push_back(id);
		if (s == T) {
			tout_[x].push_back(id);
		}
	}
	if ((m & ~in_[s][id]) != 0) {
		in_[s][id] |= m;
		push(s, id);
	}
}

// the items below the roots: D is needed only there
void SidePass::cone(const std::vector<Root> &roots) {
	for (const Sym s : {S, T}) {
		cone_[s].assign(items_[s].size(), 0);
	}
	std::vector<std::pair<Sym, std::int32_t>> stack;
	auto mark = [&](Sym s, std::int32_t id) {
		if (id >= 0 && cone_[s][id] == 0) {
			cone_[s][id] = 1;
			stack.emplace_back(s, id);
		}
	};
	for (const Root &r : roots) {
		mark(S, r.item);
	}
	while (!stack.empty()) {
		const auto [s, id] = stack.back();
		stack.pop_back();
		const auto [x, y] = items_[s][id];
		if (s == S) {
			for (const std::int32_t l : tout_[x]) {
				const std::int32_t r = find(S, items_[T][l].y, y);
				if (r >= 0 && (combine(in_[T][l], in_[S][r]) & in_[S][id]) != 0) {
					mark(T, l), mark(S, r);
				}
			}
			continue;
		}
		wrap(
			x, y,
			[&](std::int32_t o, std::int32_t c, bool) {
				mark(S, find(S, ix_.edges[o].b, ix_.edges[c].a));
			},
			false);
	}
}

bool SidePass::and_into(u64 *d, const u64 *a, const u64 *b, const u64 *c,
						const u64 *e) const {
	u64 any = 0;
	for (int w = 0; w < W; w++) {
		d[w] = a[w] & b[w] & (c != nullptr ? c[w] : ~0ULL) &
			   (e != nullptr ? e[w] : ~0ULL);
		any |= d[w];
	}
	return any != 0;
}

// rows |= v at (item, q); the new lanes go to delta and the item to the queue
void SidePass::grow(Rows &rows, Lanes &L, Sym s, std::int32_t id, int q,
					const u64 *v) {
	if (cone_[s][id] == 0) {
		return;
	}
	const std::size_t r = row(s, id, q);
	u64 any = 0;
	for (int w = 0; w < W; w++) {
		const u64 n = v[w] & ~rows[r][w];
		rows[r][w] |= n, L.delta[r][w] |= n, any |= n;
	}
	if (any != 0) {
		push(s, id);
	}
}

// pops items until the queue is empty, handing each its delta per state
template <class F> void SidePass::drain(Lanes &L, F f) {
	while (!queue_.empty()) {
		const auto [s, id] = pop();
		each(mask(s, id), [&](int q) {
			const std::size_t r = row(s, id, q);
			std::copy_n(L.delta[r], W, dq_.data() + q * W);
			std::fill_n(L.delta[r], W, 0);
		});
		f(s, id, dq_.data());
	}
}

bool SidePass::live(const u64 *d, int q) const {
	return std::any_of(d + q * W, d + (q + 1) * W, [](u64 v) { return v != 0; });
}

// D: the rules with the popped item in their body
void SidePass::up(const Rows &E, Lanes &L, Sym s, std::int32_t id, const u64 *d) {
	const auto [x, y] = items_[s][id];
	auto split = [&](std::int32_t l, std::int32_t r, bool left_new) {
		const std::int32_t h = find(S, items_[T][l].x, items_[S][r].y);
		each(mask(T, l), [&](int a) {
			if (left_new && !live(d, a)) {
				return;
			}
			each(mask(S, r), [&](int b) {
				if (!left_new && !live(d, b)) {
					return;
				}
				const u64 *da = left_new ? d + a * W : L.D[row(T, l, a)];
				const u64 *db = left_new ? L.D[row(S, r, b)] : d + b * W;
				const u64 m = st_.comb[a * st_.n + b];
				if (m != 0 && and_into(lane_.data(), da, db)) {
					each(m, [&](int c) { grow(L.D, L, S, h, c, lane_.data()); });
				}
			});
		});
	};
	if (s == T) {
		for (const std::int32_t r : sout_[y]) {
			split(id, r, true);
		}
		return;
	}
	for (const std::int32_t l : tin_[x]) {
		split(l, id, false);
	}
	wrap(x, y, [&](std::int32_t o, std::int32_t c, bool exact) {
		const std::int32_t h = find(T, ix_.edges[o].a, ix_.edges[c].b);
		each(mask(S, id), [&](int q) {
			const u64 w = st_.wrap[exact][q];
			if (w != 0 && live(d, q) &&
				and_into(lane_.data(), d + q * W, E[o], E[c])) {
				grow(L.D, L, T, h, std::countr_zero(w), lane_.data());
			}
		});
	});
}

// C and used: the rules with the popped item as head
void SidePass::down(const Rows &E, Lanes &L, Sym s, std::int32_t id, const u64 *d) {
	const auto [x, y] = items_[s][id];
	if (s == S) {
		for (const std::int32_t l : tout_[x]) {
			const std::int32_t r = find(S, items_[T][l].y, y);
			if (r < 0) {
				continue;
			}
			each(mask(T, l), [&](int a) {
				each(mask(S, r), [&](int b) {
					std::fill_n(tmp_.data(), W, 0);
					each(st_.comb[a * st_.n + b] & mask(S, id), [&](int c) {
						for (int w = 0; w < W; w++) {
							tmp_[w] |= d[c * W + w];
						}
					});
					if (and_into(lane_.data(), tmp_.data(), L.D[row(T, l, a)],
								 L.D[row(S, r, b)])) {
						grow(L.C, L, T, l, a, lane_.data());
						grow(L.C, L, S, r, b, lane_.data());
					}
				});
			});
		}
		return;
	}
	for (const EdgeKind k : {k_.free_open, k_.free_close, NORMAL}) {
		for (const std::int32_t e : ix_.out(k, x)) {
			const u64 m = leaf(ix_.edges[e]);
			if (ix_.edges[e].b == y && (m & mask(T, id)) != 0 &&
				and_into(lane_.data(), d + std::countr_zero(m) * W, E[e])) {
				or_into(L.used[e], lane_.data());
			}
		}
	}
	wrap(
		x, y,
		[&](std::int32_t o, std::int32_t c, bool exact) {
			const std::int32_t i = find(S, ix_.edges[o].b, ix_.edges[c].a);
			if (i < 0) {
				return;
			}
			each(mask(S, i), [&](int q) {
				const u64 w = st_.wrap[exact][q] & mask(T, id);
				if (w != 0 && and_into(lane_.data(), d + std::countr_zero(w) * W,
									   L.D[row(S, i, q)], E[o], E[c])) {
					grow(L.C, L, S, i, q, lane_.data());
					or_into(L.used[o], lane_.data());
					or_into(L.used[c], lane_.data());
				}
			});
		},
		false);
}

void SidePass::or_into(u64 *d, const u64 *v) const {
	for (int w = 0; w < W; w++) {
		d[w] |= v[w];
	}
}

} // namespace idr
