// Parity hull of one side (alpha: parentheses exact, bracket labels free). A pair is
// kept iff the GF(2) affine hull of the parity vectors of its exact-balanced paths
// contains 0. The hull of (u, v) is pi(u) + pi(v) + H(Cu, Cv) for the
// mutual-reachability classes Cu, Cv, so the fixpoint runs on class pairs:
//   1. boolean closure on vertex pairs, one witness vector per pair;
//   2. classes (union-find), pi(y) = witness of (root of the class, y);
//   3. affine fixpoint on class pairs (Gaussian elimination);
//   4. keep (u, v) iff pi(u) + pi(v) + offset(Cu, Cv) is in span(Cu, Cv).
#include "parity_hull.h"

#include <algorithm>
#include <bit>
#include <deque>

#include "refine_util.hpp"

namespace {

using idr::Adjacency;
using idr::check;
using idr::EdgeIndex;
using idr::GrbError;
using idr::KeyTable;
using idr::Rows;
using idr::u64;
using Pairs = std::vector<std::pair<GrB_Index, GrB_Index>>;

int top_bit(const u64 *a, int W) {
	for (int t = W - 1; t >= 0; t--) {
		if (a[t] != 0) {
			return t * 64 + 63 - std::countl_zero(a[t]);
		}
	}
	return -1;
}

void vxor(u64 *d, const u64 *a, const u64 *b, int W) {
	for (int t = 0; t < W; t++) {
		d[t] = a[t] ^ b[t];
	}
}

struct Basis {
	explicit Basis(int W) : rows(W) {}
	Rows rows;
	std::vector<std::int32_t> slot;

	[[nodiscard]] std::int32_t rank() const {
		return static_cast<std::int32_t>(rows.size());
	}
	bool reduce(u64 *w) const {
		for (;;) {
			const int p = top_bit(w, rows.words());
			if (p < 0) {
				return true;
			}
			if (slot.empty() || slot[p] < 0) {
				return false;
			}
			vxor(w, w, rows[slot[p]], rows.words());
		}
	}
};

class ParityHull {
  public:
	ParityHull(const IdrGraph *g, bool alpha)
		: ix_(g), k_(idr::side_kinds(alpha)),
		  m_(static_cast<int>(
			  std::max<std::int64_t>(alpha ? g->n_bra : g->n_par, 1))),
		  W((m_ + 63) / 64), wit_(W), pi_(W), off_(W), tmp_(W) {}

	Pairs run() {
		closure();
		classes();
		fixpoint();
		Pairs out;
		std::vector<u64> v(W);
		for (const auto &[i, j] : cell_) {
			if (i == j) {
				continue;
			}
			const std::int32_t p = pairs_.find(class_key(cls_[i], cls_[j]));
			if (p < 0) {
				throw GrbError{GrB_PANIC};
			}
			vxor(v.data(), pi_[i], pi_[j], W);
			vxor(v.data(), v.data(), off_[p], W);
			if (bs_[p].reduce(v.data())) {
				out.emplace_back(i, j);
			}
		}
		return out;
	}

  private:
	EdgeIndex ix_;
	idr::SideKinds k_;
	int m_;
	const int W;

	KeyTable cells_;
	Pairs cell_;
	Rows wit_;

	std::vector<std::int32_t> cls_;
	Rows pi_;

	KeyTable pairs_;
	std::vector<std::pair<std::int32_t, std::int32_t>> cpair_;
	Rows off_;
	std::vector<Basis> bs_;
	Adjacency out3_, in3_;
	std::deque<std::pair<std::int32_t, std::int32_t>> events_;
	std::vector<u64> tmp_;

	[[nodiscard]] u64 cell_key(GrB_Index i, GrB_Index j) const {
		return i * ix_.n() + j + 1;
	}
	[[nodiscard]] u64 class_key(std::int32_t a, std::int32_t b) const {
		return static_cast<u64>(a) * out3_.size() + b + 1;
	}
	bool unit(const idr::Edge &e, u64 *w) const {
		std::fill_n(w, W, 0);
		if (e.kind == k_.free_open || e.kind == k_.free_close) {
			w[e.lab / 64] = 1ULL << (e.lab % 64);
		}
		return e.kind != k_.exact_open && e.kind != k_.exact_close;
	}

	// phase 1: boolean D-closure with one witness per pair
	void closure() {
		const GrB_Index n = ix_.n();
		std::vector<std::int32_t> queue;
		Adjacency out1(n), in1(n);
		auto add_cell = [&](GrB_Index i, GrB_Index j, const u64 *w) {
			const u64 key = cell_key(i, j);
			if (cells_.find(key) >= 0) {
				return;
			}
			const auto id = static_cast<std::int32_t>(cell_.size());
			cell_.emplace_back(i, j);
			wit_.push(w);
			cells_.put(key, id);
			out1[i].push_back(id), in1[j].push_back(id);
			queue.push_back(id);
		};
		std::vector<u64> w(W, 0);
		for (GrB_Index i = 0; i < n; i++) {
			add_cell(i, i, w.data());
		}
		for (const idr::Edge &e : ix_.edges) {
			if (unit(e, w.data())) {
				add_cell(e.a, e.b, w.data());
			}
		}
		for (std::size_t h = 0; h < queue.size(); h++) {
			const std::int32_t c = queue[h];
			const auto [i, k] = cell_[c];
			for (std::size_t t = 0, len = out1[k].size(); t < len; t++) {
				const std::int32_t d = out1[k][t];
				vxor(w.data(), wit_[c], wit_[d], W);
				add_cell(i, cell_[d].second, w.data());
			}
			for (std::size_t t = 0, len = in1[i].size(); t < len; t++) {
				const std::int32_t d = in1[i][t];
				vxor(w.data(), wit_[d], wit_[c], W);
				add_cell(cell_[d].first, k, w.data());
			}
			ix_.pairs(k_.exact_open, k_.exact_close, i, k,
					  [&](std::int32_t o, std::int32_t cl) {
						  std::copy_n(wit_[c], W, w.data());
						  add_cell(ix_.edges[o].a, ix_.edges[cl].b, w.data());
					  });
		}
	}

	// phase 2: classes (union-find over mutual pairs) and potentials
	void classes() {
		const GrB_Index n = ix_.n();
		std::vector<GrB_Index> uf(n);
		for (GrB_Index v = 0; v < n; v++) {
			uf[v] = v;
		}
		auto find = [&](GrB_Index x) {
			while (uf[x] != x) {
				uf[x] = uf[uf[x]], x = uf[x];
			}
			return x;
		};
		for (const auto &[i, j] : cell_) {
			if (i < j && cells_.find(cell_key(j, i)) >= 0) {
				uf[find(i)] = find(j);
			}
		}
		cls_.assign(n, -1);
		std::vector<GrB_Index> root;
		for (GrB_Index v = 0; v < n; v++) {
			const GrB_Index r = find(v);
			if (cls_[r] < 0) {
				cls_[r] = static_cast<std::int32_t>(root.size());
				root.push_back(r);
			}
		}
		out3_.assign(root.size(), {}), in3_.assign(root.size(), {});
		pi_.resize(n);
		for (GrB_Index v = 0; v < n; v++) {
			cls_[v] = cls_[find(v)];
			const std::int32_t c = cells_.find(cell_key(root[cls_[v]], v));
			if (c < 0) {
				throw GrbError{GrB_PANIC};
			}
			std::copy_n(wit_[c], W, pi_[v]);
		}
	}

	void add_dir(std::int32_t p, u64 *w, bool event) {
		Basis &b = bs_[p];
		if (b.rank() == m_ || b.reduce(w)) {
			return;
		}
		if (b.slot.empty()) {
			b.slot.assign(m_, -1);
		}
		b.slot[top_bit(w, W)] = b.rank();
		b.rows.push(w);
		if (event) {
			events_.emplace_back(p, b.rank() - 1);
		}
	}

	void add_rows(std::int32_t p, std::int32_t s, bool event) {
		for (std::int32_t r = 0; s >= 0 && r < bs_[s].rank() && bs_[p].rank() < m_;
			 r++) {
			std::copy_n(bs_[s].rows[r], W, tmp_.data());
			add_dir(p, tmp_.data(), event);
		}
	}

	void join(std::int32_t a, std::int32_t b, const u64 *off, std::int32_t s1,
			  std::int32_t s2) {
		std::int32_t p = pairs_.find(class_key(a, b));
		const bool fresh = p < 0;
		if (fresh) {
			p = static_cast<std::int32_t>(cpair_.size());
			cpair_.emplace_back(a, b);
			off_.push(off);
			bs_.emplace_back(W);
			pairs_.put(class_key(a, b), p);
			out3_[a].push_back(p), in3_[b].push_back(p);
			events_.emplace_back(p, -1);
		} else if (bs_[p].rank() == m_) {
			return;
		} else {
			vxor(tmp_.data(), off, off_[p], W);
			add_dir(p, tmp_.data(), true);
		}
		add_rows(p, s1, !fresh);
		add_rows(p, s2, !fresh);
	}

	void direction(std::int32_t a, std::int32_t b, const u64 *d) {
		const std::int32_t p = pairs_.find(class_key(a, b));
		if (p >= 0) {
			std::copy_n(d, W, tmp_.data());
			add_dir(p, tmp_.data(), true);
		}
	}

	// phase 3: affine fixpoint on class pairs
	void fixpoint() {
		const auto K = static_cast<std::int32_t>(out3_.size());
		Adjacency cop(K), ccl(K);
		for (GrB_Index v = 0; v < ix_.n(); v++) {
			if (!ix_.in(k_.exact_open, v).empty()) {
				cop[cls_[v]].push_back(static_cast<std::int32_t>(v));
			}
			if (!ix_.out(k_.exact_close, v).empty()) {
				ccl[cls_[v]].push_back(static_cast<std::int32_t>(v));
			}
		}
		std::vector<u64> wv(W, 0), dv(W);
		u64 *w = wv.data();
		for (std::int32_t c = 0; c < K; c++) {
			join(c, c, w, -1, -1);
		}
		for (const idr::Edge &e : ix_.edges) {
			if (unit(e, w)) {
				vxor(w, w, pi_[e.a], W);
				vxor(w, w, pi_[e.b], W);
				join(cls_[e.a], cls_[e.b], w, -1, -1);
			}
		}
		while (!events_.empty()) {
			const auto [p, r] = events_.front();
			events_.pop_front();
			const auto [C1, C2] = cpair_[p];
			if (r >= 0) {
				std::copy_n(bs_[p].rows[r], W, dv.data());
			}
			auto emit = [&](std::int32_t a, std::int32_t b, std::int32_t s1,
							std::int32_t s2) {
				if (r < 0) {
					join(a, b, w, s1, s2);
				} else {
					direction(a, b, dv.data());
				}
			};
			// right: (C1,C2) + (C2,C3)
			for (std::size_t t = 0, len = out3_[C2].size(); t < len; t++) {
				const std::int32_t q = out3_[C2][t];
				vxor(w, off_[p], off_[q], W);
				emit(C1, cpair_[q].second, p, q);
			}
			// left: (C0,C1) + (C1,C2)
			for (std::size_t t = 0, len = in3_[C1].size(); t < len; t++) {
				const std::int32_t q = in3_[C1][t];
				vxor(w, off_[q], off_[p], W);
				emit(cpair_[q].first, C2, q, p);
			}
			// wrap: a -(_l-> u in C1 ... v in C2 -)_l-> b
			for (const std::int32_t u : cop[C1]) {
				for (const std::int32_t v : ccl[C2]) {
					ix_.pairs(k_.exact_open, k_.exact_close, u, v,
							  [&](std::int32_t o, std::int32_t cl) {
								  const std::int32_t a = ix_.edges[o].a,
													 b = ix_.edges[cl].b;
								  vxor(w, off_[p], pi_[a], W);
								  vxor(w, w, pi_[u], W);
								  vxor(w, w, pi_[v], W);
								  vxor(w, w, pi_[b], W);
								  emit(cls_[a], cls_[b], p, -1);
							  });
				}
			}
		}
	}
};

idr::Matrix pair_matrix(const Pairs &pairs, GrB_Index n) {
	std::vector<GrB_Index> i(pairs.size() + 1), j(pairs.size() + 1);
	const std::vector<char> x(pairs.size() + 1, 1);
	for (std::size_t k = 0; k < pairs.size(); k++) {
		i[k] = pairs[k].first, j[k] = pairs[k].second;
	}
	GrB_Matrix m = nullptr;
	check(GrB_Matrix_new(&m, GrB_BOOL, n, n));
	idr::Matrix out(m);
	check(GrB_Matrix_build_BOOL(m, i.data(), j.data(),
								reinterpret_cast<const bool *>(x.data()),
								pairs.size(), GrB_LOR));
	return out;
}

} // namespace

extern "C" GrB_Info parity_hull_restrict(GrB_Matrix reach, const IdrGraph *g,
										 uint32_t side, bool *restricted) {
	*restricted = false;
	if (side > 1) {
		return GrB_SUCCESS;
	}
	return idr::guard(GrB_OUT_OF_MEMORY, [&] {
		const idr::Matrix accepted =
			pair_matrix(ParityHull(g, side == 0).run(), g->n);
		check(GrB_Matrix_eWiseMult_BinaryOp(reach, nullptr, nullptr, GrB_LAND, reach,
											accepted.get(), nullptr));
		*restricted = true;
	});
}
