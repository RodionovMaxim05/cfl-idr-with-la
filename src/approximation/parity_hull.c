#include "parity_hull.h"

#include <stdlib.h>
#include <string.h>

#include "internal/grb_utils.h"

// The hull is computed on classes. R(u, v) holds iff S(u, v) is not empty; R is
// reflexive and transitive, so mutual reachability is an equivalence. Fix a
// root r_C in every class C and a potential pi(y) in S(r_C, y). For u in C1 and
// v in C2 with R(u, v), hull(S(u, v)) = pi(u) + pi(v) + H(C1, C2), with H
// depending on the classes only. Normalised by pi, the rules of the hull are
// rules on class pairs:
//   empty path:   0 in H(C, C)
//   edge x -> y:  e + pi(x) + pi(y) in H(Cx, Cy), e the unit vector of the
//                 edge's free label (0 for `normal`)
//   concatenate:  H(C1, C2) + H(C2, C3) in H(C1, C3)
//   wrap:         a -(_l-> u ... v -)_l-> b:
//                 H(Cu, Cv) + pi(a) + pi(u) + pi(v) + pi(b) in H(Ca, Cb)
// The steps:
//   1. R on vertex pairs (cells), with one vector of S(u, v) per cell;
//   2. the classes and the potentials;
//   3. H of each class pair, an offset and a basis of directions;
//   4. (u, v), u != v, is kept iff pi(u) + pi(v) + offset is in the span.

typedef uint64_t Word;

// a growable array
typedef struct {
	int64_t *v, n, cap;
} List;

// open addressing, key > 0 -> value
typedef struct {
	uint64_t *key, cap, used;
	int64_t *val;
} Map;

// directions in echelon form: slot[b] is the row whose highest bit is b
typedef struct {
	int64_t rank, cap;
	Word *rows;
	int64_t *slot; // m entries, NULL while rank is 0
} Basis;

typedef struct {
	GrB_Index n;
	int64_t m, words; // free labels, words of a vector
	// free and normal edges (x, y, label or -1); per vertex the exact opens into
	// it and the closes out of it, as (other end, label)
	int64_t ne, ecap;
	GrB_Index *ex, *ey;
	int64_t *el;
	List *op, *cl;
	// step 1: the cells (i, j) with a vector each, by first and second vertex
	Map cell;
	int64_t ncells, ccap;
	GrB_Index *ci, *cj;
	Word *wit;
	List *out, *in;
	// step 2: per vertex its class and potential; per class its vertices with
	// exact opens into them and closes out of them
	int64_t *cls, K;
	Word *pi;
	List *cop, *ccl;
	// step 3: the class pairs, by first and second class, and the events: a new
	// pair (row -1) or a new direction (its row)
	Map pair;
	int64_t np, pcap;
	int64_t *c1, *c2;
	Word *off;
	Basis *bs;
	List *pout, *pin, ev;
	Word *tmp, *sum, *dir;
	bool oom;
} Hull;

#define VEC(base, i) ((base) + ((size_t)(i) * (size_t)h->words))

static bool resize(void **p, int64_t count, size_t size) {
	void *q = realloc(*p, (size_t)count * size);
	if (q) {
		*p = q;
	}
	return q != NULL;
}

static bool push(List *l, int64_t x) {
	if (l->n == l->cap) {
		const int64_t cap = l->cap ? 2 * l->cap : 4;
		if (!resize((void **)&l->v, cap, sizeof(int64_t))) {
			return false;
		}
		l->cap = cap;
	}
	l->v[l->n++] = x;
	return true;
}

static uint64_t mix(uint64_t x) {
	x ^= x >> 33U;
	x *= 0xff51afd7ed558ccdULL;
	x ^= x >> 33U;
	x *= 0xc4ceb9fe1a85ec53ULL;
	return x ^ (x >> 33U);
}

static int64_t map_get(const Map *m, uint64_t key) {
	if (m->cap == 0) {
		return -1;
	}
	uint64_t p = mix(key) & (m->cap - 1);
	while (m->key[p] != 0 && m->key[p] != key) {
		p = (p + 1) & (m->cap - 1);
	}
	return m->key[p] == key ? m->val[p] : -1;
}

// key must be absent
static bool map_put(Map *m, uint64_t key, int64_t val) {
	if (2 * (m->used + 1) > m->cap) {
		Map g = {.cap = m->cap ? 2 * m->cap : 1024};
		g.key = calloc(g.cap, sizeof(uint64_t));
		g.val = malloc(g.cap * sizeof(int64_t));
		if (!g.key || !g.val) {
			free(g.key);
			free(g.val);
			return false;
		}
		for (uint64_t s = 0; s < m->cap; s++) {
			if (m->key[s] != 0) {
				map_put(&g, m->key[s], m->val[s]);
			}
		}
		free(m->key);
		free(m->val);
		*m = g;
	}
	uint64_t p = mix(key) & (m->cap - 1);
	while (m->key[p] != 0) {
		p = (p + 1) & (m->cap - 1);
	}
	m->key[p] = key;
	m->val[p] = val;
	m->used++;
	return true;
}

static void vxor(const Hull *h, Word *d, const Word *a, const Word *b) {
	for (int64_t t = 0; t < h->words; t++) {
		d[t] = a[t] ^ b[t];
	}
}

// the unit vector of label l, 0 for l < 0
static void unit(const Hull *h, Word *d, int64_t l) {
	memset(d, 0, h->words * sizeof(Word));
	if (l >= 0) {
		d[l / 64] = 1ULL << (uint64_t)(l % 64);
	}
}

static int64_t top_bit(const Hull *h, const Word *a) {
	for (int64_t t = h->words - 1; t >= 0; t--) {
		if (a[t]) {
			return (t * 64) + 63 - __builtin_clzll(a[t]);
		}
	}
	return -1;
}

// reduces w by the basis; true if w is in its span
static bool reduce(const Hull *h, const Basis *b, Word *w) {
	for (;;) {
		const int64_t top = top_bit(h, w);
		if (top < 0) {
			return true;
		}
		if (!b->slot || b->slot[top] < 0) {
			return false;
		}
		vxor(h, w, w, VEC(b->rows, b->slot[top]));
	}
}

// ---- step 1

// the cell (i, j) with vector h->tmp, if it is new
static void cell_add(Hull *h, GrB_Index i, GrB_Index j) {
	const uint64_t key = (i * h->n) + j + 1;
	if (h->oom || map_get(&h->cell, key) >= 0) {
		return;
	}
	if (h->ncells == h->ccap) {
		const int64_t cap = h->ccap ? 2 * h->ccap : 1024;
		if (!resize((void **)&h->ci, cap, sizeof(GrB_Index)) ||
			!resize((void **)&h->cj, cap, sizeof(GrB_Index)) ||
			!resize((void **)&h->wit, cap * h->words, sizeof(Word))) {
			h->oom = true;
			return;
		}
		h->ccap = cap;
	}
	const int64_t c = h->ncells++;
	h->ci[c] = i;
	h->cj[c] = j;
	memcpy(VEC(h->wit, c), h->tmp, h->words * sizeof(Word));
	h->oom |=
		!map_put(&h->cell, key, c) || !push(&h->out[i], c) || !push(&h->in[j], c);
}

static void closure(Hull *h) {
	memset(h->tmp, 0, h->words * sizeof(Word));
	for (GrB_Index v = 0; v < h->n; v++) {
		cell_add(h, v, v);
	}
	for (int64_t e = 0; e < h->ne; e++) {
		unit(h, h->tmp, h->el[e]);
		cell_add(h, h->ex[e], h->ey[e]);
	}
	for (int64_t c = 0; c < h->ncells && !h->oom; c++) {
		const GrB_Index i = h->ci[c], k = h->cj[c];
		for (int64_t t = 0; t < h->out[k].n; t++) { // (i, k) (k, j)
			const int64_t d = h->out[k].v[t];
			vxor(h, h->tmp, VEC(h->wit, c), VEC(h->wit, d));
			cell_add(h, i, h->cj[d]);
		}
		for (int64_t t = 0; t < h->in[i].n; t++) { // (j, i) (i, k)
			const int64_t d = h->in[i].v[t];
			vxor(h, h->tmp, VEC(h->wit, d), VEC(h->wit, c));
			cell_add(h, h->ci[d], k);
		}
		for (int64_t x = 0; x < h->op[i].n; x += 2) { // a -(_l-> i ... k -)_l-> b
			for (int64_t y = 0; y < h->cl[k].n; y += 2) {
				if (h->op[i].v[x + 1] == h->cl[k].v[y + 1]) {
					memcpy(h->tmp, VEC(h->wit, c), h->words * sizeof(Word));
					cell_add(h, (GrB_Index)h->op[i].v[x], (GrB_Index)h->cl[k].v[y]);
				}
			}
		}
	}
}

// ---- step 2

static GrB_Index find(GrB_Index *parent, GrB_Index x) {
	while (parent[x] != x) {
		parent[x] = parent[parent[x]];
		x = parent[x];
	}
	return x;
}

static void classes(Hull *h, GrB_Index *parent, GrB_Index *root) {
	for (GrB_Index v = 0; v < h->n; v++) {
		parent[v] = v;
		h->cls[v] = -1;
	}
	for (int64_t c = 0; c < h->ncells; c++) {
		const GrB_Index i = h->ci[c], j = h->cj[c];
		if (i < j && map_get(&h->cell, (j * h->n) + i + 1) >= 0) {
			parent[find(parent, i)] = find(parent, j);
		}
	}
	for (GrB_Index v = 0; v < h->n; v++) {
		const GrB_Index r = find(parent, v);
		if (h->cls[r] < 0) {
			root[h->K] = r;
			h->cls[r] = h->K++;
		}
		h->cls[v] = h->cls[r];
	}
	for (GrB_Index v = 0; v < h->n; v++) { // the root reaches its whole class
		const int64_t c = map_get(&h->cell, (root[h->cls[v]] * h->n) + v + 1);
		memcpy(VEC(h->pi, v), VEC(h->wit, c), h->words * sizeof(Word));
	}
}

// ---- step 3

static void event(Hull *h, int64_t p, int64_t row) {
	h->oom |= !push(&h->ev, p) || !push(&h->ev, row);
}

// adds direction w (clobbered) to pair p
static void basis_add(Hull *h, int64_t p, Word *w, bool new_event) {
	Basis *b = &h->bs[p];
	if (b->rank == h->m || reduce(h, b, w)) {
		return;
	}
	if (!b->slot) {
		b->slot = malloc(h->m * sizeof(int64_t));
		if (!b->slot) {
			h->oom = true;
			return;
		}
		for (int64_t t = 0; t < h->m; t++) {
			b->slot[t] = -1;
		}
	}
	if (b->rank == b->cap) {
		const int64_t cap = b->cap ? 2 * b->cap : 4;
		if (!resize((void **)&b->rows, cap * h->words, sizeof(Word))) {
			h->oom = true;
			return;
		}
		b->cap = cap;
	}
	memcpy(VEC(b->rows, b->rank), w, h->words * sizeof(Word));
	b->slot[top_bit(h, w)] = b->rank++;
	if (new_event) {
		event(h, p, b->rank - 1);
	}
}

static int64_t pair_new(Hull *h, int64_t c1, int64_t c2, const Word *off) {
	if (h->np == h->pcap) {
		const int64_t cap = h->pcap ? 2 * h->pcap : 256;
		if (!resize((void **)&h->c1, cap, sizeof(int64_t)) ||
			!resize((void **)&h->c2, cap, sizeof(int64_t)) ||
			!resize((void **)&h->off, cap * h->words, sizeof(Word)) ||
			!resize((void **)&h->bs, cap, sizeof(Basis))) {
			h->oom = true;
			return -1;
		}
		h->pcap = cap;
	}
	const int64_t p = h->np++;
	h->c1[p] = c1;
	h->c2[p] = c2;
	memcpy(VEC(h->off, p), off, h->words * sizeof(Word));
	h->bs[p] = (Basis){0};
	h->oom |= !map_put(&h->pair, ((uint64_t)c1 * h->K) + c2 + 1, p) ||
			  !push(&h->pout[c1], p) || !push(&h->pin[c2], p);
	return h->oom ? -1 : p;
}

// joins the point off (h->sum) with the directions of pairs s1, s2 (or -1) into
// the hull of (c1, c2)
static void join(Hull *h, int64_t c1, int64_t c2, int64_t s1, int64_t s2) {
	int64_t p = map_get(&h->pair, ((uint64_t)c1 * h->K) + c2 + 1);
	const bool fresh = p < 0;
	if (fresh) {
		p = pair_new(h, c1, c2, h->sum);
		if (p < 0) {
			return;
		}
	} else {
		vxor(h, h->tmp, h->sum, VEC(h->off, p));
		basis_add(h, p, h->tmp, true);
	}
	const int64_t from[2] = {s1, s2};
	for (int t = 0; t < 2; t++) {
		for (int64_t r = 0; from[t] >= 0 && r < h->bs[from[t]].rank; r++) {
			memcpy(h->tmp, VEC(h->bs[from[t]].rows, r), h->words * sizeof(Word));
			basis_add(h, p, h->tmp, !fresh);
		}
	}
	if (fresh) {
		event(h, p, -1);
	}
}

// adds direction h->dir to the hull of (c1, c2), if it is there; a pair made
// later copies the directions from its own new event
static void direct(Hull *h, int64_t c1, int64_t c2) {
	const int64_t p = map_get(&h->pair, ((uint64_t)c1 * h->K) + c2 + 1);
	if (p >= 0) {
		memcpy(h->tmp, h->dir, h->words * sizeof(Word));
		basis_add(h, p, h->tmp, true);
	}
}

static void fixpoint(Hull *h) {
	memset(h->sum, 0, h->words * sizeof(Word));
	for (int64_t c = 0; c < h->K; c++) {
		join(h, c, c, -1, -1);
	}
	for (int64_t e = 0; e < h->ne; e++) {
		unit(h, h->sum, h->el[e]);
		vxor(h, h->sum, h->sum, VEC(h->pi, h->ex[e]));
		vxor(h, h->sum, h->sum, VEC(h->pi, h->ey[e]));
		join(h, h->cls[h->ex[e]], h->cls[h->ey[e]], -1, -1);
	}
	for (int64_t e = 0; e < h->ev.n && !h->oom; e += 2) {
		const int64_t p = h->ev.v[e], row = h->ev.v[e + 1];
		const int64_t C1 = h->c1[p], C2 = h->c2[p];
		if (row >= 0) {
			memcpy(h->dir, VEC(h->bs[p].rows, row), h->words * sizeof(Word));
		}
		for (int64_t t = 0; t < h->pout[C2].n; t++) { // (C1, C2) (C2, C3)
			const int64_t q = h->pout[C2].v[t];
			if (row < 0) {
				vxor(h, h->sum, VEC(h->off, p), VEC(h->off, q));
				join(h, C1, h->c2[q], p, q);
			} else {
				direct(h, C1, h->c2[q]);
			}
		}
		for (int64_t t = 0; t < h->pin[C1].n; t++) { // (C0, C1) (C1, C2)
			const int64_t q = h->pin[C1].v[t];
			if (row < 0) {
				vxor(h, h->sum, VEC(h->off, q), VEC(h->off, p));
				join(h, h->c1[q], C2, q, p);
			} else {
				direct(h, h->c1[q], C2);
			}
		}
		for (int64_t x = 0; x < h->cop[C1].n; x++) { // a -(_l-> u ... v -)_l-> b
			const int64_t u = h->cop[C1].v[x];
			for (int64_t y = 0; y < h->ccl[C2].n; y++) {
				const int64_t v = h->ccl[C2].v[y];
				for (int64_t s = 0; s < h->op[u].n; s += 2) {
					for (int64_t z = 0; z < h->cl[v].n; z += 2) {
						if (h->op[u].v[s + 1] != h->cl[v].v[z + 1]) {
							continue;
						}
						const int64_t a = h->op[u].v[s], b = h->cl[v].v[z];
						if (row < 0) {
							vxor(h, h->sum, VEC(h->off, p), VEC(h->pi, a));
							vxor(h, h->sum, h->sum, VEC(h->pi, u));
							vxor(h, h->sum, h->sum, VEC(h->pi, v));
							vxor(h, h->sum, h->sum, VEC(h->pi, b));
							join(h, h->cls[a], h->cls[b], p, -1);
						} else {
							direct(h, h->cls[a], h->cls[b]);
						}
					}
				}
			}
		}
	}
}

// ---- the graph

// kind 0: a free (label >= 0) or normal edge; 1: an exact open; 2: a close
static GrB_Info read_edges(Hull *h, GrB_Matrix m, int64_t label, int kind) {
	GrB_Info info = GrB_SUCCESS;
	GrB_Index nz = 0, *rows = NULL, *cols = NULL;
	if (!m) {
		return GrB_SUCCESS;
	}
	GRB_TRY(GrB_Matrix_nvals(&nz, m));
	rows = malloc((nz + 1) * sizeof(GrB_Index));
	cols = malloc((nz + 1) * sizeof(GrB_Index));
	if (!rows || !cols) {
		info = GrB_OUT_OF_MEMORY;
		goto cleanup;
	}
	GRB_TRY(GrB_Matrix_extractTuples_BOOL(rows, cols, NULL, &nz, m));
	if (kind == 0 && h->ne + (int64_t)nz > h->ecap) {
		const int64_t cap = 2 * (h->ne + (int64_t)nz);
		if (!resize((void **)&h->ex, cap, sizeof(GrB_Index)) ||
			!resize((void **)&h->ey, cap, sizeof(GrB_Index)) ||
			!resize((void **)&h->el, cap, sizeof(int64_t))) {
			info = GrB_OUT_OF_MEMORY;
			goto cleanup;
		}
		h->ecap = cap;
	}
	for (GrB_Index e = 0; e < nz; e++) {
		if (kind == 0) {
			h->ex[h->ne] = rows[e];
			h->ey[h->ne] = cols[e];
			h->el[h->ne++] = label;
		} else if (kind == 1) {
			h->oom |= !push(&h->op[cols[e]], (int64_t)rows[e]) ||
					  !push(&h->op[cols[e]], label);
		} else {
			h->oom |= !push(&h->cl[rows[e]], (int64_t)cols[e]) ||
					  !push(&h->cl[rows[e]], label);
		}
	}
cleanup:
	free(rows);
	free(cols);
	return info;
}

static void free_lists(List *l, int64_t count) {
	for (int64_t i = 0; l && i < count; i++) {
		free(l[i].v);
	}
	free(l);
}

GrB_Info parity_hull(GrB_Matrix *accepted, const IdrGraph *graph, bool alpha) {
	GrB_Info info = GrB_SUCCESS;
	const GrB_Index n = graph->n;
	const int64_t n_ex = alpha ? graph->n_par : graph->n_bra;
	const int64_t n_fr = alpha ? graph->n_bra : graph->n_par;
	GrB_Matrix *ex_open = alpha ? graph->open_par : graph->open_bra;
	GrB_Matrix *ex_close = alpha ? graph->close_par : graph->close_bra;
	GrB_Matrix *fr_open = alpha ? graph->open_bra : graph->open_par;
	GrB_Matrix *fr_close = alpha ? graph->close_bra : graph->close_par;
	Hull hull = {.n = n, .m = n_fr > 0 ? n_fr : 1};
	Hull *h = &hull;
	h->words = (h->m + 63) / 64;
	GrB_Index *parent = malloc(n * sizeof(GrB_Index));
	GrB_Index *root = malloc(n * sizeof(GrB_Index));
	h->op = calloc(n, sizeof(List));
	h->cl = calloc(n, sizeof(List));
	h->out = calloc(n, sizeof(List));
	h->in = calloc(n, sizeof(List));
	h->cls = malloc(n * sizeof(int64_t));
	h->pi = malloc(n * h->words * sizeof(Word));
	h->tmp = malloc(3 * h->words * sizeof(Word));
	*accepted = NULL;
	if (!parent || !root || !h->op || !h->cl || !h->out || !h->in || !h->cls ||
		!h->pi || !h->tmp) {
		info = GrB_OUT_OF_MEMORY;
		goto cleanup;
	}
	h->sum = h->tmp + h->words;
	h->dir = h->sum + h->words;

	for (int64_t l = 0; l < n_fr; l++) {
		GRB_TRY(read_edges(h, fr_open[l], l, 0));
		GRB_TRY(read_edges(h, fr_close[l], l, 0));
	}
	GRB_TRY(read_edges(h, graph->normal, -1, 0));
	for (int64_t l = 0; l < n_ex; l++) {
		GRB_TRY(read_edges(h, ex_open[l], l, 1));
		GRB_TRY(read_edges(h, ex_close[l], l, 2));
	}

	closure(h);
	if (!h->oom) {
		classes(h, parent, root);
	}
	h->cop = calloc(h->K, sizeof(List));
	h->ccl = calloc(h->K, sizeof(List));
	h->pout = calloc(h->K, sizeof(List));
	h->pin = calloc(h->K, sizeof(List));
	if (h->oom || !h->cop || !h->ccl || !h->pout || !h->pin) {
		info = GrB_OUT_OF_MEMORY;
		goto cleanup;
	}
	for (GrB_Index v = 0; v < n; v++) {
		h->oom |= (h->op[v].n && !push(&h->cop[h->cls[v]], (int64_t)v)) ||
				  (h->cl[v].n && !push(&h->ccl[h->cls[v]], (int64_t)v));
	}
	fixpoint(h);
	if (h->oom) {
		info = GrB_OUT_OF_MEMORY;
		goto cleanup;
	}

	GRB_TRY(GrB_Matrix_new(accepted, GrB_BOOL, n, n));
	for (int64_t c = 0; c < h->ncells; c++) {
		const GrB_Index i = h->ci[c], j = h->cj[c];
		if (i == j) {
			continue;
		}
		// every cell has the pair of its classes
		const int64_t p =
			map_get(&h->pair, ((uint64_t)h->cls[i] * h->K) + h->cls[j] + 1);
		vxor(h, h->tmp, VEC(h->pi, i), VEC(h->pi, j));
		vxor(h, h->tmp, h->tmp, VEC(h->off, p));
		if (reduce(h, &h->bs[p], h->tmp)) {
			GRB_TRY(GrB_Matrix_setElement_BOOL(*accepted, true, i, j));
		}
	}
	GRB_TRY(GrB_Matrix_wait(*accepted, GrB_MATERIALIZE));

cleanup:
	if (info != GrB_SUCCESS) {
		GrB_Matrix_free(accepted);
	}
	free(parent);
	free(root);
	free(h->ex);
	free(h->ey);
	free(h->el);
	free_lists(h->op, (int64_t)n);
	free_lists(h->cl, (int64_t)n);
	free_lists(h->out, (int64_t)n);
	free_lists(h->in, (int64_t)n);
	free(h->cell.key);
	free(h->cell.val);
	free(h->ci);
	free(h->cj);
	free(h->wit);
	free(h->cls);
	free(h->pi);
	free_lists(h->cop, h->K);
	free_lists(h->ccl, h->K);
	free_lists(h->pout, h->K);
	free_lists(h->pin, h->K);
	free(h->pair.key);
	free(h->pair.val);
	free(h->c1);
	free(h->c2);
	free(h->off);
	for (int64_t p = 0; p < h->np; p++) {
		free(h->bs[p].rows);
		free(h->bs[p].slot);
	}
	free(h->bs);
	free(h->ev.v);
	free(h->tmp);
	return info;
}
