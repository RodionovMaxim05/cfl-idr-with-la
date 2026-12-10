#include "tree_automaton.hpp"

#include <algorithm>
#include <cstdint>

namespace idr {
namespace {

using Out = std::vector<int>;

template <class F> TreeAutomaton make(int n, int m, F f) {
	TreeAutomaton t;
	t.n = n;
	t.open.assign(m, 0);
	t.close.assign(m, 0);
	t.final.assign(n, 0);
	t.final[0] = 1;
	for (int s = 0; s < n; s++) {
		t.cross.push_back(s);
	}
	for (int a = 0; a < n; a++) {
		for (int b = 0; b < n; b++) {
			t.off.push_back(static_cast<int>(t.res.size()));
			f(a, b, t.res);
		}
	}
	t.off.push_back(static_cast<int>(t.res.size()));
	return t;
}

void add_unique(Out &out, std::size_t from, int s) {
	if (std::find(out.begin() + static_cast<std::ptrdiff_t>(from), out.end(), s) ==
		out.end()) {
		out.push_back(s);
	}
}

// escd4: a state is (closes, opens), the loose letters of the checked kind on each
// side of a piece: E none, U none crossed, XU innermost uncrossed, X innermost maybe
// crossed. A loose pair must cross an exact pair, so two uncrossed innermost
// partners give no state.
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

void escd4_combine(int a, int b, Out &out) {
	const std::size_t from = out.size();
	const int c1 = a / 4, o1 = a % 4, c2 = b / 4, o2 = b % 4;
	auto add = [&](int c, int o) { add_unique(out, from, c * 4 + o); };
	if (o1 == E || c2 == E) {
		add(join(c1, c2, c1 != E ? c1 : c2), join(o1, o2, o2 != E ? o2 : o1));
		return;
	}
	if (uncrossed(o1) && uncrossed(c2)) {
		return;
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
}

} // namespace

TreeAutomaton escd4(int m) {
	TreeAutomaton t = make(16, m, escd4_combine);
	t.nested = true;
	std::fill(t.open.begin(), t.open.end(), E * 4 + U);
	std::fill(t.close.begin(), t.close.end(), U * 4 + E);
	for (int s = 0; s < 16; s++) {
		t.cross[s] = (s / 4 != E ? X : E) * 4 + (s % 4 != E ? X : E);
	}
	return t;
}

} // namespace idr
