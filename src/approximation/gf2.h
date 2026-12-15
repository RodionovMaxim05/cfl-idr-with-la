#pragma once

#include "group.h"

/// GF(2)^64 as a Group: the element of a path is the sum (xor) of the codes of
/// its labels, a subgroup the span of its generators. With at most 64 labels
/// the code of label l is bit l, so the element is the parity vector (the count
/// of each label mod 2). With more, a code is 64 pseudo-random bits: a linear
/// map of the parity vector, so a path with parity 0 still has element 0, and
/// an element outside a subgroup of rank r falls into it with probability about
/// 2^(r - 64). A subgroup grows to at most max_rank generators; with 0 it stays
/// {0}, and a coset keeps one element: a witness.

/// The group for m labels; NULL out of memory.
Group *gf2_group(int64_t m, int64_t max_rank);

void gf2_group_free(Group *g); // g may be NULL
