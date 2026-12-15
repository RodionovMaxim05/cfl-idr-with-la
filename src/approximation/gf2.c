#include "gf2.h"

#include <stdlib.h>

typedef struct {
	Group group;
	int64_t m, max_rank; // the labels, the most generators of a span
	bool oom;
} Gf2;

// a subgroup, the span of rows; the highest bit of a row is 0 in all later rows
struct Subgroup {
	int32_t rank, cap;
	uint64_t *rows;
};

// w minus its part in the span of h's rows, 0 iff w is in the span: w ^ row is
// less than w iff w has the row's highest bit
static uint64_t reduce(const Subgroup *h, uint64_t w) {
	for (int32_t i = 0; i < h->rank; i++) {
		const uint64_t x = w ^ h->rows[i];
		w = x < w ? x : w;
	}
	return w;
}

// ==== the Group

static void element(Group *self, void *e, int64_t l) {
	uint64_t x = 0;
	if (l >= 0 && ((const Gf2 *)self)->m <= 64) {
		x = 1ULL << (uint64_t)l;
	} else if (l >= 0) { // the mixing steps of splitmix64
		x = ((uint64_t)l + 1) * 0x9e3779b97f4a7c15ULL;
		x = (x ^ (x >> 30U)) * 0xbf58476d1ce4e5b9ULL;
		x = (x ^ (x >> 27U)) * 0x94d049bb133111ebULL;
		x ^= x >> 31U;
	}
	*(uint64_t *)e = x;
}

static void add(Group *self, void *d, const void *a, const void *b) {
	(void)self;
	*(uint64_t *)d = *(const uint64_t *)a ^ *(const uint64_t *)b;
}

// in GF(2), -a = a
static void neg(Group *self, void *d, const void *a) {
	(void)self;
	*(uint64_t *)d = *(const uint64_t *)a;
}

static bool insert(Group *self, Subgroup *h, const void *e) {
	Gf2 *g = (Gf2 *)self;
	if (h->rank == g->max_rank) {
		return false;
	}
	const uint64_t w = reduce(h, *(const uint64_t *)e);
	if (w == 0) {
		return false;
	}
	if (h->rank == h->cap) {
		const int32_t cap = h->cap ? 2 * h->cap : 4;
		uint64_t *rows = realloc(h->rows, (size_t)cap * sizeof(uint64_t));
		if (!rows) {
			g->oom = true;
			return false;
		}
		h->rows = rows;
		h->cap = cap;
	}
	h->rows[h->rank++] = w;
	return true;
}

static bool contains(Group *self, const Subgroup *h, const void *e) {
	(void)self;
	return reduce(h, *(const uint64_t *)e) == 0;
}

static int64_t rank(Group *self, const Subgroup *h) {
	(void)self;
	return h->rank;
}

static const void *generator(Group *self, const Subgroup *h, int64_t i) {
	(void)self;
	return &h->rows[i];
}

static void subgroup_free(Group *self, Subgroup *h) {
	(void)self;
	free(h->rows);
}

static bool oom(Group *self) { return ((const Gf2 *)self)->oom; }

Group *gf2_group(int64_t m, int64_t max_rank) {
	Gf2 *g = calloc(1, sizeof(Gf2));
	if (!g) {
		return NULL;
	}
	g->m = m;
	g->max_rank = max_rank;
	g->group = (Group){.elem_size = sizeof(uint64_t),
					   .sub_size = sizeof(Subgroup),
					   .element = element,
					   .add = add,
					   .neg = neg,
					   .sub = {.insert = insert,
							   .contains = contains,
							   .rank = rank,
							   .generator = generator,
							   .free = subgroup_free},
					   .oom = oom};
	return &g->group;
}

void gf2_group_free(Group *g) { free(g); }
