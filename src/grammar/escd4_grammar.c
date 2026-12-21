#include "grammar.h"

// escd4: one side of COM. The grammar matches the side's own brackets ( )
// exactly; the other kind [ ] is free and only a tree automaton watches it.
//
// The grammar, a and b over the labels, S_E the start:
//   S_E -> eps
//   S_c -> T S_b       for c in combine[T][b]
//   T   -> normal | [_a S_E ]_a | [_a | ]_a | (_b S_q )_b
// S_q derives a suffix of a piece (a whole path, or the inside of an exact
// pair) read into state q; a piece is a chain of atoms T. normal is an edge
// with no bracket, (_b S_q )_b the atom image[q]. [_a S_E ]_a is the only
// place where free labels are compared. Its inside is E: a free bracket
// inside would cross [_a or ]_a, of its own kind. The inside of (_b S_q )_b
// may be any q: the kinds interleave.
//
// The automaton: a state is three bits of the suffix's unmatched free
// brackets: any ], any [, and whether the innermost ] is maybe crossed by an
// exact pair, which means nothing without ]. So 6 states, Eo, Uo, Xo being
// E, U, X with [ left over:
//   E   no ]
//   U   ], the innermost uncrossed
//   X   ], the innermost maybe crossed
// The third bit is what makes [_a S_E ]_a check labels. In [_a normal ]_b,
// ]_b gives U, and a [ in front of U has no state: the pair can pass only as
// [_a S_E ]_a, so only if a = b. Without the bit, [ would cancel the ] and
// reach E. A [ must still cancel a maybe crossed ]: in [_a (_c ]_b )_c, ]_b is
// inside an exact pair, so it gives X and its label is lost.
//
// Examples, read right to left with the tables below; a path is accepted if
// it can reach E:
//   normal                    yes  E
//   [_a                       no   Eo: [ left over
//   ]_a [_a                   no   [_a: Eo, ] on Eo: Uo
//   [_a ]_a                   yes  [_a S_E ]_a, its inside E
//   [_a ]_b                   no   ]_b: U, [ on U: none
//   [_a normal ]_b            no   the same
//   [_a (_c )_c ]_b           no   ]_b: U, EE keeps U, [ on U: none
//   [_a [_b ]_b ]_c           no   ]_c: U, EE keeps U, [ on U: none
//   (_c ]_a [_b )_c           no   inside: Uo, XX on E: Xo
//   [_a (_c ]_a )_c           yes  inside ]_a: U, XE on E: X, [ on X: E
//   [_a (_c ]_b )_c           yes  the same, a false pair: ]_b's label is lost
//   (_c [_a )_c ]_a           yes  ]_a: U, inside [_a: Eo, EX on U: E
//   (_c [_a )_c ]_b           yes  the same, a false pair
//   [_a (_c [_b )_c ]_b ]_d   yes  ]_b ]_d: U, EX on U: X, [ on X: E; a false
//                                  pair that 8 states (U split by what lies
//                                  behind the innermost ]) reject
//
// combine[T][b], the states of T S for S of state b ("-": none):
//   b:         E   Eo  U         Uo        X         Xo
//   normal,
//   [_a S_E ]_a,
//   EE         E   Eo  U         Uo        X         Xo
//   [          Eo  Eo  -         -         E|Eo|U|X  Eo|Uo|Xo
//   ]          U   Uo  U         Uo        U         Uo
//   EX         Eo  Eo  E|Eo|U|X  Eo|Uo|Xo  E|Eo|U|X  Eo|Uo|Xo
//   XE         X   Xo  X         Xo        X         Xo
//   XX         Xo  Xo  X|Xo      Xo        X|Xo      Xo
// image[q], an exact pair around a piece of state q seen from outside: its ]
// and its [, each none (E) or maybe crossed (X):
//   E -> EE, Eo -> EX, U X -> XE, Uo Xo -> XX.
//
// Why the table is so:
//   - T's [ meet S's ]. Counts are not kept, so after they meet the [, the ]
//     or none are left over, uncrossed or maybe crossed; a single [ stays
//     uncrossed.
//   - An uncrossed [ never meets an uncrossed ]: such a pair nests cleanly
//     with the exact brackets, and only [_a S_E ]_a builds it.
//   - An exact pair hides the labels of the free brackets inside, so they
//     become maybe crossed and may meet anything.
//   - A suffix's [ never meet a ] later, so of them only "any" is kept.
// In LAGraph the atoms of the identity rows are one symbol keep, and the
// inside of an exact pair is P_k -> S_q Eps for image[q] = k, so there are 4
// such atoms, not 6. The rules are binary: Start -> S_E Eps,
// W_k = (_b P_k )_b -> A H_k with H_k -> P_k B, [_a S_E ]_a -> O F with
// F -> Start C, a symbol per bracket. The S_q are the PAT family S_{q,0}:
// KEEP is a SCALE, STEP a CONV with combine[T] as the state map, FROM_S a
// PROJECT.
enum { E, Eo, U, Uo, X, Xo, R };
enum { EE, EX, XE, XX, OPEN, CLOSE, ATOMS };
#define B(q) (1U << (q))

static const uint32_t combine[ATOMS][R] = {
	[EX] = {B(Eo), B(Eo), B(E) | B(Eo) | B(U) | B(X), B(Eo) | B(Uo) | B(Xo),
			B(E) | B(Eo) | B(U) | B(X), B(Eo) | B(Uo) | B(Xo)},
	[XE] = {B(X), B(Xo), B(X), B(Xo), B(X), B(Xo)},
	[XX] = {B(Xo), B(Xo), B(X) | B(Xo), B(Xo), B(X) | B(Xo), B(Xo)},
	[OPEN] = {B(Eo), B(Eo), 0, 0, B(E) | B(Eo) | B(U) | B(X), B(Eo) | B(Uo) | B(Xo)},
	[CLOSE] = {B(U), B(Uo), B(U), B(Uo), B(U), B(Uo)},
};

static const int image[R] = {EE, EX, XE, XX, XE, XX};

static const LAGraph_Pat_state_map *transitions(int atom) {
	LAGraph_Pat_state_entry ents[R * R];
	uint32_t n = 0;
	for (int b = 0; b < R; b++) {
		for (int c = 0; c < R; c++) {
			if (combine[atom][b] >> c & 1) {
				ents[n++] = (LAGraph_Pat_state_entry){c, b};
			}
		}
	}
	return pat_map_new(n, ents);
}

MRGrammar_t escd4_grammar(int64_t n_par, int64_t n_bra, bool has_normal,
						  bool alpha) {
	const uint32_t n_ex = (uint32_t)(alpha ? n_par : n_bra);
	const uint32_t n_fr = (uint32_t)(alpha ? n_bra : n_par);
	const int32_t ex_open = (int32_t)(alpha ? 0 : 2 * n_par);
	const int32_t fr_open = (int32_t)(alpha ? 2 * n_par : 0);
	const int32_t normal = (int32_t)(2 * n_par + 2 * n_bra);
	MRGrammarConfig config = {.kind = alpha ? MR_GRAMMAR_ALPHA : MR_GRAMMAR_BETA,
							  .exclude_index = -1};

	int32_t nonterms_count = NT_START + 1;
#define NEW(n) ((nonterms_count += (int32_t)(n)) - (int32_t)(n))
	const int32_t eps = NEW(1), s = NEW(R * R), keep = NEW(1), o = NEW(n_fr),
				  c = NEW(n_fr), f = NEW(n_fr), a = NEW(n_ex), b = NEW(n_ex),
				  p = NEW(XX + 1), h = NEW((XX + 1) * n_ex), w = NEW(XX + 1);
#undef NEW

	MRGrammar_t gr =
		make_grammar(128, normal + has_normal, nonterms_count, config, 1);
	if (!gr.rules) {
		return gr;
	}
	int64_t r = 0;
	const int ix_n = LAGraph_EWNCF_INDEX_NONTERM, ix_a = LAGraph_EWNCF_INDEX_PROD_A,
			  ix_b = LAGraph_EWNCF_INDEX_PROD_B;
#define RULE(...) (gr.rules[r++] = (LAGraph_rule_EWCNF){__VA_ARGS__})
	const LAGraph_Pat_role S = {LAGraph_PAT_SYM_S, s, (int64_t)R * R, R, 1};
	const LAGraph_Pat_role plain = {LAGraph_PAT_SYM_PLAIN, 0, 0, 0, 0};
#define PAT(k, idx, role0, role1, role2, ...)                                       \
	pat_new((LAGraph_rule_Pat){.kind = (k),                                         \
							   .group = LAGraph_PAT_GROUP_XOR,                      \
							   .masks = 1,                                          \
							   .states = R,                                         \
							   .idx_count = (idx),                                  \
							   .role = {role0, role1, role2},                       \
							   __VA_ARGS__})
#define S_(q) (s + (q) * R)
#define FROM_S(lhs, q)                                                              \
	RULE(lhs, S_(q), eps, 0, 0,                                                     \
		 PAT(LAGraph_PAT_PROJECT, 1, plain, S, plain, .block_symbol = S_(q)))
#define KEEP(sym)                                                                   \
	RULE(s, sym, s, 0, 0, PAT(LAGraph_PAT_SCALE, 1, S, plain, S, .element = 0))
#define STEP(atom, sym, count, flags)                                               \
	RULE(s, sym, s, count, flags,                                                   \
		 PAT(LAGraph_PAT_CONV, (count) ? (count) : 1, S, plain, S,                  \
			 .state = transitions(atom)))

	FROM_S(NT_START, E);
	RULE(S_(E), -1, -1, 0, 0,
		 PAT(LAGraph_PAT_EPS, 1, S, plain, plain, .block_symbol = S_(E)));
	RULE(eps, -1, -1, 0, 0);
	KEEP(keep);
	if (has_normal) {
		RULE(keep, TERM(normal), -1, 0, 0);
	}

	if (n_fr > 0) {
		RULE(o, TERM(fr_open), -1, n_fr, ix_n | ix_a);
		RULE(c, TERM(fr_open + n_fr), -1, n_fr, ix_n | ix_a);
		RULE(keep, o, f, n_fr, ix_a | ix_b);
		RULE(f, NT_START, c, n_fr, ix_n | ix_b);
		STEP(OPEN, o, n_fr, ix_a);
		STEP(CLOSE, c, n_fr, ix_a);
	}

	if (n_ex > 0) {
		RULE(a, TERM(ex_open), -1, n_ex, ix_n | ix_a);
		RULE(b, TERM(ex_open + n_ex), -1, n_ex, ix_n | ix_a);
		for (int q = 0; q < R; q++) {
			FROM_S(p + image[q], q);
		}
		for (int k = EE; k <= XX; k++) {
			const int32_t h_k = h + k * (int32_t)n_ex;
			RULE(h_k, p + k, b, n_ex, ix_n | ix_b);
			RULE(k == EE ? keep : w + k, a, h_k, n_ex, ix_a | ix_b);
			if (k != EE) {
				STEP(k, w + k, 0, 0);
			}
		}
	}
#undef STEP
#undef KEEP
#undef FROM_S
#undef PAT
#undef RULE
#undef S_
#undef B
	gr.rules_count = r;
	return gr;
}
