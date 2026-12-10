#pragma once

#include <span>
#include <vector>

namespace idr {

/// Bottom-up tree automaton over the letters of the other bracket kind, run by the
/// derivations of one side: a letter is a leaf (`open`, `close`), a concatenation is
/// in `combine(a, b)`, a piece wrapped in an exact pair is in `cross[s]`, and if
/// `nested` a checked pair around a final piece is in `id`. Each accepts every
/// interleaved Dyck word.
struct TreeAutomaton {
	int n = 0;
	int id = 0;
	bool nested = false;
	std::vector<int> open, close;
	std::vector<int> cross;
	std::vector<char> final;
	std::vector<int> off, res; ///< combine(a, b) = res[off[a*n+b] .. off[a*n+b+1])

	[[nodiscard]] std::span<const int> combine(int a, int b) const {
		const auto k = static_cast<std::size_t>(a) * n + b;
		return {res.data() + off[k], res.data() + off[k + 1]};
	}
};

TreeAutomaton escd4(int m);
TreeAutomaton any(int m);
TreeAutomaton par(int k, int m);
TreeAutomaton end(int m);
TreeAutomaton cnt(int m);
TreeAutomaton product(const TreeAutomaton &x, const TreeAutomaton &y);

} // namespace idr
