#include "ta_grammar.h"

#include <cstdint>
#include <cstdlib>
#include <cstring>
#include <vector>

#include "tree_automaton.hpp"

namespace {

constexpr std::uint8_t IN = LAGraph_EWNCF_INDEX_NONTERM;
constexpr std::uint8_t IA = LAGraph_EWNCF_INDEX_PROD_A;
constexpr std::uint8_t IB = LAGraph_EWNCF_INDEX_PROD_B;

} // namespace

// The pair rules of ta_grammar.h in binary form: A_i / B_i derive the exact
// letters, T<cross(q)> -> A_i E<q>_i, E<q>_i -> S<q> B_i, and
// T<id> -> open_j F_j, F_j -> START close_j. The grammar is unambiguous, so the
// solver multiplies a sparse atom matrix by a piece matrix, never two pieces.
extern "C" MRGrammar_t ta_grammar(int64_t n_par, int64_t n_bra, bool has_normal,
								  bool alpha) {
	const auto n_ex = static_cast<int32_t>(alpha ? n_par : n_bra);
	const auto n_ch = static_cast<int32_t>(alpha ? n_bra : n_par);
	const auto t = idr::escd4(n_ch);
	const int32_t NT_S0 = 1, NT_T0 = NT_S0 + t.n, NT_A0 = NT_T0 + t.n,
				  NT_B0 = NT_A0 + n_ex, NT_E0 = NT_B0 + n_ex,
				  NT_F0 = NT_E0 + t.n * n_ex;
	const int64_t nonterms_count = NT_F0 + n_ch;
	auto term = [&](int64_t t_id) {
		return static_cast<int32_t>(nonterms_count + t_id);
	};
	const int32_t ex_open = term(alpha ? 0 : 2 * n_par), ex_close = ex_open + n_ex;
	const int32_t ch_open = term(alpha ? 2 * n_par : 0), ch_close = ch_open + n_ch;

	auto S = [&](int q) { return q == t.id ? NT_START : NT_S0 + q; };
	auto T = [&](int q) { return NT_T0 + q; };
	std::vector<char> atom(t.n, 0);
	std::vector<LAGraph_rule_EWCNF> rules;
	auto rule = [&](int32_t lhs, int32_t a, int32_t b, uint32_t count = 0,
					uint8_t indexed = 0) {
		rules.push_back({lhs, a, b, count, indexed, nullptr});
	};
	auto leaf = [&](int q, int32_t a, int32_t b, uint32_t count = 0,
					uint8_t indexed = 0) {
		atom[q] = 1;
		rule(T(q), a, b, count, indexed);
	};

	rule(NT_START, -1, -1);
	if (has_normal) {
		leaf(t.id, term(2 * n_par + 2 * n_bra), -1);
	}
	if (n_ch > 0) { // escd4 gives every label the same leaf states
		const auto c = static_cast<uint32_t>(n_ch);
		leaf(t.open[0], ch_open, -1, c, IA);
		leaf(t.close[0], ch_close, -1, c, IA);
		leaf(t.id, ch_open, NT_F0, c, IA | IB);
		rule(NT_F0, NT_START, ch_close, c, IN | IB);
	}
	if (n_ex > 0) {
		const auto c = static_cast<uint32_t>(n_ex);
		rule(NT_A0, ex_open, -1, c, IN | IA);
		rule(NT_B0, ex_close, -1, c, IN | IA);
		for (int q = 0; q < t.n; q++) {
			const int32_t E = NT_E0 + q * n_ex;
			leaf(t.cross[q], NT_A0, E, c, IA | IB);
			rule(E, S(q), NT_B0, c, IN | IB);
		}
	}
	for (int a = 0; a < t.n; a++) {
		for (int b = 0; b < t.n && atom[a] != 0; b++) {
			for (int r : t.combine(a, b)) {
				rule(S(r), T(a), S(b));
			}
		}
	}

	MRGrammar_t gr = {};
	const std::size_t bytes = rules.size() * sizeof(LAGraph_rule_EWCNF);
	gr.rules = static_cast<LAGraph_rule_EWCNF *>(std::malloc(bytes));
	if (gr.rules == nullptr) {
		return gr;
	}
	std::memcpy(gr.rules, rules.data(), bytes);
	gr.config = {alpha ? MR_GRAMMAR_ALPHA : MR_GRAMMAR_BETA, -1};
	gr.k = 1;
	gr.rules_count = static_cast<int64_t>(rules.size());
	gr.terms_count = 2 * n_par + 2 * n_bra + (has_normal ? 1 : 0);
	gr.nonterms_count = nonterms_count;
	return gr;
}
