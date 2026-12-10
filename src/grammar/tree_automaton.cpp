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

TreeAutomaton any(int m) {
	return make(1, m, [](int, int, Out &out) { out.push_back(0); });
}

// state = bit mask of the groups with odd parity
TreeAutomaton par(int k, int m) {
	TreeAutomaton t =
		make(1 << k, m, [](int a, int b, Out &out) { out.push_back(a ^ b); });
	for (int j = 0; j < m; j++) {
		t.open[j] = t.close[j] = 1 << (j % k);
	}
	return t;
}

// state = (first, last), each none (0), open (1) or close (2)
TreeAutomaton end(int m) {
	TreeAutomaton t = make(9, m, [](int a, int b, Out &out) {
		const int f1 = a / 3, l1 = a % 3, f2 = b / 3, l2 = b % 3;
		out.push_back((f1 != 0 ? f1 : f2) * 3 + (l2 != 0 ? l2 : l1));
	});
	std::fill(t.open.begin(), t.open.end(), 1 * 3 + 1);
	std::fill(t.close.begin(), t.close.end(), 2 * 3 + 2);
	for (int s = 0; s < 9; s++) {
		t.final[s] = static_cast<char>(s / 3 != 2 && s % 3 != 1);
	}
	return t;
}

// state = (closes, opens), each 0, 1 or 2 (>= 2)
TreeAutomaton cnt(int m) {
	TreeAutomaton t = make(9, m, [](int a, int b, Out &out) {
		const std::size_t from = out.size();
		// a clipped 2 stands for any count >= 2; counts up to 6 reach every result
		auto top = [](int v) { return v == 2 ? 6 : v; };
		for (int p1 = a / 3; p1 <= top(a / 3); p1++) {
			for (int q1 = a % 3; q1 <= top(a % 3); q1++) {
				for (int p2 = b / 3; p2 <= top(b / 3); p2++) {
					for (int q2 = b % 3; q2 <= top(b % 3); q2++) {
						const int p = p1 + std::max(p2 - q1, 0);
						const int q = q2 + std::max(q1 - p2, 0);
						add_unique(out, from, std::min(p, 2) * 3 + std::min(q, 2));
					}
				}
			}
		}
	});
	std::fill(t.open.begin(), t.open.end(), 0 * 3 + 1);
	std::fill(t.close.begin(), t.close.end(), 1 * 3 + 0);
	return t;
}

TreeAutomaton product(const TreeAutomaton &x, const TreeAutomaton &y) {
	const int n = y.n;
	TreeAutomaton t =
		make(x.n * n, static_cast<int>(x.open.size()), [&](int a, int b, Out &out) {
			for (int rx : x.combine(a / n, b / n)) {
				for (int ry : y.combine(a % n, b % n)) {
					out.push_back(rx * n + ry);
				}
			}
		});
	t.id = x.id * n + y.id;
	t.nested = x.nested || y.nested;
	for (std::size_t j = 0; j < x.open.size(); j++) {
		t.open[j] = x.open[j] * n + y.open[j];
		t.close[j] = x.close[j] * n + y.close[j];
	}
	for (int s = 0; s < t.n; s++) {
		t.final[s] = static_cast<char>(x.final[s / n] != 0 && y.final[s % n] != 0);
		t.cross[s] = x.cross[s / n] * n + y.cross[s % n];
	}
	return t;
}

} // namespace idr
