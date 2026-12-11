// Shared parts of the refinement steps: GraphBLAS errors as exceptions, the edges of
// an IdrGraph with their indexes, rows of bit words and a map.
#pragma once

#include <GraphBLAS.h>

#include <algorithm>
#include <cstddef>
#include <cstdint>
#include <memory>
#include <new>
#include <type_traits>
#include <unordered_map>
#include <utility>
#include <vector>

#include "cfl_idr.h"

namespace idr {

using u64 = std::uint64_t;
using Adjacency = std::vector<std::vector<std::int32_t>>;

struct GrbError {
	GrB_Info info;
};

inline void check(GrB_Info info) {
	if (info != GrB_SUCCESS) {
		throw GrbError{info};
	}
}

template <class F> GrB_Info guard(GrB_Info on_oom, F f) {
	try {
		f();
		return GrB_SUCCESS;
	} catch (const GrbError &e) {
		return e.info;
	} catch (const std::bad_alloc &) {
		return on_oom;
	}
}

struct MatrixFree {
	void operator()(GrB_Matrix m) const { GrB_Matrix_free(&m); }
};
using Matrix = std::unique_ptr<std::remove_pointer_t<GrB_Matrix>, MatrixFree>;

inline std::vector<std::pair<GrB_Index, GrB_Index>> tuples(GrB_Matrix m) {
	std::vector<std::pair<GrB_Index, GrB_Index>> out;
	if (m == nullptr) {
		return out;
	}
	GrB_Index nz = 0;
	check(GrB_Matrix_nvals(&nz, m));
	std::vector<GrB_Index> i(nz + 1), j(nz + 1);
	check(GrB_Matrix_extractTuples_BOOL(i.data(), j.data(), nullptr, &nz, m));
	out.reserve(nz);
	for (GrB_Index e = 0; e < nz; e++) {
		out.emplace_back(i[e], j[e]);
	}
	return out;
}

using Pairs = std::vector<std::pair<GrB_Index, GrB_Index>>;

inline Matrix pair_matrix(const Pairs &pairs, GrB_Index n) {
	std::vector<GrB_Index> i(pairs.size() + 1), j(pairs.size() + 1);
	const std::vector<char> x(pairs.size() + 1, 1);
	for (std::size_t k = 0; k < pairs.size(); k++) {
		i[k] = pairs[k].first, j[k] = pairs[k].second;
	}
	GrB_Matrix m = nullptr;
	check(GrB_Matrix_new(&m, GrB_BOOL, n, n));
	Matrix out(m);
	check(GrB_Matrix_build_BOOL(m, i.data(), j.data(),
								reinterpret_cast<const bool *>(x.data()),
								pairs.size(), GrB_LOR));
	return out;
}

enum EdgeKind : std::uint8_t { OP, CP, OB, CB, NORMAL, KINDS };

struct Edge {
	std::int32_t a, b, lab;
	EdgeKind kind;
};

struct SideKinds {
	EdgeKind exact_open, exact_close, free_open, free_close;
};
constexpr SideKinds side_kinds(bool alpha) {
	return alpha ? SideKinds{OP, CP, OB, CB} : SideKinds{OB, CB, OP, CP};
}

class EdgeIndex {
  public:
	explicit EdgeIndex(const IdrGraph *g)
		: n_(g->n), in_(KINDS * n_), out_(KINDS * n_) {
		auto add = [&](GrB_Matrix m, EdgeKind kind, std::int64_t lab) {
			for (auto [a, b] : tuples(m)) {
				edges.push_back({static_cast<std::int32_t>(a),
								 static_cast<std::int32_t>(b),
								 static_cast<std::int32_t>(lab), kind});
			}
		};
		const struct {
			GrB_Matrix *m;
			std::int64_t count;
			EdgeKind kind;
		} groups[] = {{g->open_par, g->n_par, OP},
					  {g->close_par, g->n_par, CP},
					  {g->open_bra, g->n_bra, OB},
					  {g->close_bra, g->n_bra, CB}};
		for (const auto &group : groups) {
			for (std::int64_t l = 0; l < group.count; l++) {
				add(group.m[l], group.kind, l);
			}
		}
		add(g->normal, NORMAL, 0);
		for (std::size_t e = 0; e < edges.size(); e++) {
			in_[edges[e].kind * n_ + edges[e].b].push_back(
				static_cast<std::int32_t>(e));
			out_[edges[e].kind * n_ + edges[e].a].push_back(
				static_cast<std::int32_t>(e));
		}
	}

	std::vector<Edge> edges;

	[[nodiscard]] GrB_Index n() const { return n_; }
	[[nodiscard]] const std::vector<std::int32_t> &in(EdgeKind k,
													  GrB_Index v) const {
		return in_[k * n_ + v];
	}
	[[nodiscard]] const std::vector<std::int32_t> &out(EdgeKind k,
													   GrB_Index v) const {
		return out_[k * n_ + v];
	}
	// the same-label pairs o, c of kinds ko, kc around x ... y (o -> x, y -> c), or
	// inside it (x -> o, c -> y)
	template <class F>
	void pairs(EdgeKind ko, EdgeKind kc, GrB_Index x, GrB_Index y, F f,
			   bool around = true) const {
		for (std::int32_t o : around ? in(ko, x) : out(ko, x)) {
			for (std::int32_t c : around ? out(kc, y) : in(kc, y)) {
				if (edges[o].lab == edges[c].lab) {
					f(o, c);
				}
			}
		}
	}

  private:
	GrB_Index n_;
	Adjacency in_, out_;
};

class Rows {
  public:
	explicit Rows(int w, std::size_t n = 0) : w_(w), data_(n * w, 0) {}

	[[nodiscard]] int words() const { return w_; }
	[[nodiscard]] std::size_t size() const { return data_.size() / w_; }
	u64 *operator[](std::size_t i) { return data_.data() + i * w_; }
	const u64 *operator[](std::size_t i) const { return data_.data() + i * w_; }
	[[nodiscard]] bool bit(std::size_t i, int r) const {
		return ((data_[i * w_ + r / 64] >> (r % 64)) & 1) != 0;
	}
	void push(const u64 *v) { data_.insert(data_.end(), v, v + w_); }
	void resize(std::size_t n) { data_.resize(n * w_, 0); }
	void zero(std::size_t n = SIZE_MAX) {
		std::fill_n(data_.begin(), std::min(n, size()) * w_, 0);
	}
	template <class F> void each(std::size_t n, F f) {
		for (std::size_t i = 0; i < n; i++) {
			for (int w = 0; w < w_; w++) {
				f(data_[i * w_ + w], i, w);
			}
		}
	}

  private:
	int w_;
	std::vector<u64> data_;
};

class KeyTable {
  public:
	[[nodiscard]] std::int32_t find(u64 k) const {
		const auto it = m_.find(k);
		return it == m_.end() ? -1 : it->second;
	}
	void put(u64 k, std::int32_t v) { m_.emplace(k, v); }

  private:
	std::unordered_map<u64, std::int32_t> m_;
};

} // namespace idr
