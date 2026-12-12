// One side of mutual refinement: the Dyck grammar of the exact kind,
//   S -> eps | T S,   T -> free letter | normal | (_i S )_i | [_j S ]_j (S final)
// with the States of the free letters on each derivation. inside() finds the
// items S(x, y), T(x, y) and the states of their derivations.
// pass() then runs W words of lanes over the same items: lane r sees only the
// edges with bit r in E, D(item, q) holds the lanes deriving the item in state q,
// C(item, q) the lanes needing it to complete their roots, and used(e) the lanes
// whose derivations use e.
#pragma once

#include <deque>

#include "refine_util.hpp"

namespace idr {

// A tree automaton over the derivations, a set of states as the bits of a u64;
// state 0 is the only final one. n = 1: plain Dyck; 16: escd4, the loose free
// letters (closes, opens); 64: escd4 x the parities of the labels j mod 2.
struct States {
	explicit States(int n);
	int n;
	u64 letter[2][2]{};	 // a free [open, close] letter, by label mod 2
	u64 comb[64 * 64]{}; // T S, by the states of T and S
	u64 wrap[2][64]{};	 // [_j S ]_j, (_i S )_i by the state of S
};

class SidePass {
  public:
	enum Sym { S, T };
	struct Item {
		std::int32_t x, y;
	};
	struct Lanes {
		explicit Lanes(int w) : D(w), C(w), delta(w), used(w) {}
		Rows D, C, delta, used;
	};
	struct Root {
		std::int32_t item; // an S item
		int lane;
	};

	SidePass(const EdgeIndex &ix, bool alpha, int states = 64)
		: ix_(ix), k_(side_kinds(alpha)), st_(states), sout_(ix.n()), tin_(ix.n()),
		  tout_(ix.n()) {}

	[[nodiscard]] std::int32_t find(Sym s, GrB_Index x, GrB_Index y) const {
		return keys_[s].find(x * ix_.n() + y);
	}
	[[nodiscard]] std::size_t states() const { return total_; }
	// a root's lanes that derive it in a final state
	[[nodiscard]] bool derives(const Lanes &L, const Root &r) const;
	// the items and their states; returns the off-diagonal pairs with a final state
	Pairs inside();
	// D bottom-up, then C and used top-down from the roots
	void pass(const Rows &E, const std::vector<Root> &roots, Lanes &L);

  private:
	const EdgeIndex &ix_;
	SideKinds k_;
	States st_;
	std::vector<Item> items_[2];
	std::vector<u64> in_[2];
	std::vector<std::size_t> off_[2];
	std::size_t total_ = 0;
	std::vector<char> queued_[2];
	KeyTable keys_[2];
	Adjacency sout_, tin_, tout_;
	std::deque<std::pair<Sym, std::int32_t>> queue_;
	std::vector<char> cone_[2];
	int W = 1;
	std::vector<u64> tmp_ = std::vector<u64>(64), lane_ = std::vector<u64>(64),
					 dq_ = std::vector<u64>(64 * 64);

	[[nodiscard]] u64 mask(Sym s, std::int32_t id) const { return in_[s][id]; }
	[[nodiscard]] std::size_t row(Sym s, std::int32_t id, int q) const;
	[[nodiscard]] u64 leaf(const Edge &e) const;
	[[nodiscard]] u64 combine(u64 a, u64 b) const;
	template <class F>
	void wrap(std::int32_t x, std::int32_t y, F f, bool around = true) const;
	std::pair<Sym, std::int32_t> pop();
	void push(Sym s, std::int32_t id);
	void add(Sym s, GrB_Index x, GrB_Index y, u64 m);
	void cone(const std::vector<Root> &roots);
	bool and_into(u64 *d, const u64 *a, const u64 *b, const u64 *c = nullptr,
				  const u64 *e = nullptr) const;
	void grow(Rows &rows, Lanes &L, Sym s, std::int32_t id, int q, const u64 *v);
	template <class F> void drain(Lanes &L, F f);
	[[nodiscard]] bool live(const u64 *d, int q) const;
	void up(const Rows &E, Lanes &L, Sym s, std::int32_t id, const u64 *d);
	void down(const Rows &E, Lanes &L, Sym s, std::int32_t id, const u64 *d);
	void or_into(u64 *d, const u64 *v) const;
};

} // namespace idr
