#include "grammar.h"

// escd4: the state of a piece of a path is its unmatched free letters, the
// closes and the opens (state closes * 4 + opens), each side one of
//   E   none,
//   U   all uncrossed by an exact pair,
//   XU  the innermost uncrossed, the others maybe crossed,
//   X   the innermost maybe crossed.
// The rules for a piece T S:
//   1. the closes of T and S join, and so do the opens (join);
//   2. T's opens meet S's closes, and two uncrossed innermost ones never match;
//   3. counts are not kept, so after they meet the opens, the closes or none
//      are left over, and a left over part is uncrossed, or maybe crossed
//      unless the whole side was uncrossed;
//   4. an exact pair around a piece makes its letters maybe crossed (wrap).
enum { E, U, XU, X };
#define R 16 // the states
#define OPEN (E * 4 + U)
#define CLOSE (U * 4 + E)

static bool uncrossed(int side) { return side == U || side == XU; }

static uint32_t bit(int closes, int opens) { return 1U << (closes * 4 + opens); }

// rule 1: one side made of `outer` and `inner`, the innermost letters
static int join(int outer, int inner) {
	if (inner == E) {
		return outer;
	}
	if (outer == E) {
		return inner;
	}
	return inner == U && outer != U ? XU : inner;
}

// the set of states of T S, for T of state a and S of state b
static uint32_t combine(int a, int b) {
	const int ac = a / 4, ao = a % 4, bc = b / 4, bo = b % 4;
	if (ao == E || bc == E) {
		return bit(join(bc, ac), join(ao, bo));
	}
	if (uncrossed(ao) && uncrossed(bc)) { // rule 2
		return 0;
	}
	// rule 3: all matched, opens left or closes left
	uint32_t out = bit(ac, bo) | bit(ac, join(U, bo)) | bit(join(U, ac), bo);
	if (ao != U) {
		out |= bit(ac, join(X, bo));
	}
	if (bc != U) {
		out |= bit(join(X, ac), bo);
	}
	return out;
}

// rule 4: the state of an exact pair around a piece of state q
static int wrap(int q) { return (q / 4 == E ? E : X) * 4 + (q % 4 == E ? E : X); }

// the transitions of an atom of state a: S_c -> T S_b for c in combine(a, b)
static const LAGraph_Pat_state_map *transitions(int a) {
	LAGraph_Pat_state_entry ents[R * R];
	uint32_t n = 0;
	for (int b = 0; b < R; b++) {
		for (int c = 0; c < R; c++) {
			if (combine(a, b) >> c & 1) {
				ents[n++] = (LAGraph_Pat_state_entry){c, b};
			}
		}
	}
	return pat_map_new(n, ents);
}

// The grammar. T S reads T in front of S, so the automaton runs as a word
// automaton over the atoms T, right to left from state 0 (E, E): the family S_{q,0}
// of the PAR2E grammar, with the escd4 states q instead of its valid-endpoint
// states. An exact pair changes the state, so its inside is projected out by wrap
// image, wrapped by plain rules and read as an atom of that state.
MRGrammar_t escd4_grammar(int64_t n_par, int64_t n_bra, bool has_normal,
						  bool alpha) {
	const int64_t n_ex = alpha ? n_par : n_bra, n_fr = alpha ? n_bra : n_par;
	MRGrammarConfig config = {.kind = alpha ? MR_GRAMMAR_ALPHA : MR_GRAMMAR_BETA,
							  .exclude_index = -1};
	// terminals: opens, then closes of each kind, parentheses first
	const int32_t ex_open = (int32_t)(alpha ? 0 : 2 * n_par);
	const int32_t fr_open = (int32_t)(alpha ? 2 * n_par : 0);
	const int32_t normal = (int32_t)(2 * n_par + 2 * n_bra);

	// the wrap images E_E, E_X, X_E, X_X, numbered 0..3
	const int images[] = {0, E * 4 + X, X * 4 + E, X * 4 + X}, n_img = 4;

	// nonterminals: Start, Eps, S_{q,qe}; by image k the inside P_k,
	// H_{k,i} = P_k B_i and the atom W_k = A_i H_{k,i}; A_i, B_i (exact), O_j, C_j
	// (free), F_j = Start C_j; Q, the atoms of state 0: `normal`, O_j F_j and the
	// exact pairs of image 0
	const int32_t eps = 1, s = 2, p = s + R * R, w_base = p + n_img,
				  h = w_base + n_img;
	const int32_t a = h + n_img * (int32_t)n_ex, b = a + (int32_t)n_ex,
				  o = b + (int32_t)n_ex, c = o + (int32_t)n_fr,
				  f = c + (int32_t)n_fr, q_atom = f + (int32_t)n_fr,
				  nonterms_count = q_atom + 1;
#define NT_S(q) (s + (q) * R) // S_{q,0}

	// 5 rules for Start, Eps and Q, 6 for the free kind, 2 + R + 3 per image for
	// the exact kind
	MRGrammar_t gr =
		make_grammar(13 + R + 3 * n_img, 2 * n_par + 2 * n_bra + has_normal,
					 nonterms_count, config, /*k=*/1);
	if (!gr.rules) {
		return gr;
	}
	int64_t r = 0;
	const LAGraph_Pat_role S = {LAGraph_PAT_SYM_S, s, (int64_t)R * R, R, 1};
	const LAGraph_Pat_role plain = {LAGraph_PAT_SYM_PLAIN, 0, 0, 0, 0};
#define RULE(...) (gr.rules[r++] = (LAGraph_rule_EWCNF){__VA_ARGS__})
#define PAT(k, idx, role0, role1, role2, ...)                                       \
	pat_new((LAGraph_rule_Pat){.kind = (k),                                         \
							   .group = LAGraph_PAT_GROUP_XOR,                      \
							   .masks = 1,                                          \
							   .states = R,                                         \
							   .idx_count = (idx),                                  \
							   .role = {role0, role1, role2},                       \
							   __VA_ARGS__})
	const int ix_n = LAGraph_EWNCF_INDEX_NONTERM, ix_a = LAGraph_EWNCF_INDEX_PROD_A,
			  ix_b = LAGraph_EWNCF_INDEX_PROD_B;

	// Start -> S_{0,0} Eps, S_{0,0} -> eps, Eps -> eps
	RULE(NT_START, NT_S(0), eps, 0, 0,
		 PAT(LAGraph_PAT_PROJECT, 1, plain, S, plain, .block_symbol = NT_S(0)));
	RULE(NT_S(0), -1, -1, 0, 0,
		 PAT(LAGraph_PAT_EPS, 1, S, plain, plain, .block_symbol = NT_S(0)));
	RULE(eps, -1, -1, 0, 0);

	// Q -> `normal` | O_j F_j, F_j -> Start C_j; S_q -> Q S_q
	if (has_normal) {
		RULE(q_atom, TERM(normal), -1, 0, 0);
	}
	RULE(s, q_atom, s, 0, 0, PAT(LAGraph_PAT_SCALE, 1, S, plain, S, .element = 0));

	// the free letters: O_j -> `[_j`, C_j -> `]_j`, S_c -> O_j S_b for c in
	// combine(OPEN, b), the same for C_j
	if (n_fr > 0) {
		const uint32_t count = (uint32_t)n_fr;
		RULE(o, TERM(fr_open), -1, count, ix_n | ix_a);
		RULE(c, TERM(fr_open + n_fr), -1, count, ix_n | ix_a);
		RULE(q_atom, o, f, count, ix_a | ix_b);
		RULE(f, NT_START, c, count, ix_n | ix_b);
		RULE(s, o, s, count, ix_a,
			 PAT(LAGraph_PAT_CONV, count, S, plain, S, .state = transitions(OPEN)));
		RULE(s, c, s, count, ix_a,
			 PAT(LAGraph_PAT_CONV, count, S, plain, S, .state = transitions(CLOSE)));
	}

	// the exact pairs: A_i -> `(_i`, B_i -> `)_i`, P_{image(q)} -> S_q Eps,
	// H_{k,i} -> P_k B_i, W_k -> A_i H_{k,i} and S_c -> W_k S_b for c in
	// combine(images[k], b); image 0 is an atom Q
	if (n_ex > 0) {
		const uint32_t count = (uint32_t)n_ex;
		RULE(a, TERM(ex_open), -1, count, ix_n | ix_a);
		RULE(b, TERM(ex_open + n_ex), -1, count, ix_n | ix_a);
		for (int k = 0; k < n_img; k++) {
			for (int q = 0; q < R; q++) {
				if (wrap(q) == images[k]) {
					RULE(p + k, NT_S(q), eps, 0, 0,
						 PAT(LAGraph_PAT_PROJECT, 1, plain, S, plain,
							 .block_symbol = NT_S(q)));
				}
			}
			const int32_t h_k = h + k * (int32_t)n_ex;
			RULE(h_k, p + k, b, count, ix_n | ix_b);
			if (images[k] == 0) {
				RULE(q_atom, a, h_k, count, ix_a | ix_b);
				continue;
			}
			RULE(w_base + k, a, h_k, count, ix_a | ix_b);
			RULE(s, w_base + k, s, 0, 0,
				 PAT(LAGraph_PAT_CONV, 1, S, plain, S,
					 .state = transitions(images[k])));
		}
	}
#undef PAT
#undef RULE
#undef NT_S
	gr.rules_count = r;
	return gr;
}
