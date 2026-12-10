#pragma once

#include "grammar_analysis_utils.h"

#ifdef __cplusplus
extern "C" {
#endif

/**
 * @brief Alpha (parentheses exact) or beta (brackets exact) grammar, restricted by
 * the escd4 tree automaton over the letters of the other ("checked") kind.
 *
 * A state of a piece is (closes, opens): its unmatched checked letters at the left
 * and the right end. Each end is one of
 *   E   none;
 *   U   none of them inside an exact pair;
 *   XU  some inside an exact pair, but not the innermost one;
 *   X   any.
 * Only (E, E) is final.
 *
 * Rules (START = S<(E, E)>; T<q> is an atom, S<q> a piece):
 *   START -> eps
 *   S<r> -> T<a> S<b>                        r in combine(a, b)
 *   T<(E, U)> -> open_j,  T<(U, E)> -> close_j,  T<(E, E)> -> unlabeled edge
 *   T<cross(q)> -> (_i S<q> )_i              cross turns U and XU into X
 *   T<(E, E)> -> open_j START close_j        a properly nested checked pair
 * combine(a, b) matches the unmatched opens of a with the closes of b, innermost
 * first, and gives no state when both innermost partners are outside exact pairs
 * (the last rule derives such pairs).
 */
MRGrammar_t ta_grammar(int64_t n_par, int64_t n_bra, bool has_normal, bool alpha);

#ifdef __cplusplus
}
#endif
