#pragma once

#include <stdbool.h>
#include <stddef.h>
#include <stdint.h>

/// A subgroup of a Group, defined by the group's implementation: all zero
/// bytes for {0}; it may own memory.
typedef struct Subgroup Subgroup;

/// An abelian group and its subgroups, for the values of parity_hull.c. Every
/// path has an element, the sum of the elements of its edges' labels; the
/// value of a fact is a coset off + H of a subgroup H, the smallest holding
/// the elements of its paths. Elements are `elem_size` bytes, subgroups
/// `sub_size` bytes. Every operation takes the group itself first; an
/// implementation embeds the Group as its first field.
typedef struct Group Group;
struct Group {
	size_t elem_size, sub_size;

	/// e := the element of label l (0 for l < 0)
	void (*element)(Group *self, void *e, int64_t l);
	/// d := a + b, d := -a
	void (*add)(Group *self, void *d, const void *a, const void *b);
	void (*neg)(Group *self, void *d, const void *a);

	struct {
		/// h := h + <e>; true if h grew
		bool (*insert)(Group *self, Subgroup *h, const void *e);
		/// true if e is in h
		bool (*contains)(Group *self, const Subgroup *h, const void *e);
		/// h's generators: count and the i-th
		int64_t (*rank)(Group *self, const Subgroup *h);
		const void *(*generator)(Group *self, const Subgroup *h, int64_t i);
		void (*free)(Group *self, Subgroup *h);
	} sub;

	/// true once an operation ran out of memory
	bool (*oom)(Group *self);
};
