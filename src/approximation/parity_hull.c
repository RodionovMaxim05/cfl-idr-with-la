#include "parity_hull.h"

#include <stdlib.h>
#include <string.h>

#include "gf2.h"
#include "idr_graph.h"
#include "internal/grb_utils.h"

// A path's parity vector counts each free label mod 2. The value of a fact
// (A, x, y), A a symbol of the grammar, is the affine hull of the vectors of
// the paths from x to y that derive A: a coset off + H of a subgroup H of
// GF(2)^64 (group.h, gf2.c; more than 64 labels are mapped to 64 bits, which
// can only keep more pairs). (u, v), u != v, is kept iff 0 is in the value of
// (Start, u, v).
//
// The solver runs on classes. Classes are the sets of mutual reachability by
// Start, each with a root r, and pi(y), the potential of y, is the vector of
// one path from r to y. A path from u to v maps edge by edge to a path of the
// class graph, whose edge x -> y goes from Cx to Cy with vector
// e + pi(x) - pi(y): the same word, its vector plus pi(u) - pi(v), as the
// potentials of the inner vertices cancel. So
//   hull(u, v) is in pi(v) - pi(u) + H(Cu, Cv),
// H the value of (Start, Cu, Cv) on the class graph: sound for any grammar,
// equal when a path between two vertices of a class can be inserted anywhere
// in a path of the grammar.
//
// The file:
//   containers   List, Map
//   the solver   values (cosets), facts, and the worklist up to the fixpoint
//   the hull     regroup, and the four steps of grammar_hull:
//     1. the solver on the vertices with one vector per fact (a witness);
//     2. find_classes: the classes and the potentials;
//     3. the solver on the classes with hulls;
//     4. keep_pairs: (u, v), u != v, is kept iff pi(u) - pi(v) is in H;
//   the side     parity_hull: grammar_hull on a side's default grammar.

// ==== containers

// a growable array
typedef struct {
	int64_t *v, n, cap;
} List;

// open addressing, key > 0 -> value
typedef struct {
	uint64_t *key, cap, used;
	int64_t *val;
} Map;

// grows *p to count items of size bytes
static bool resize(void **p, int64_t count, size_t size) {
	void *q = realloc(*p, (size_t)count * size);
	if (q) {
		*p = q;
	}
	return q != NULL;
}

static bool list_push(List *l, int64_t x) {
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

// count lists
static void lists_free(List *l, int64_t count) {
	for (int64_t i = 0; l && i < count; i++) {
		free(l[i].v);
	}
	free(l);
}

static uint64_t mix(uint64_t x) {
	x ^= x >> 33U;
	x *= 0xff51afd7ed558ccdULL;
	x ^= x >> 33U;
	x *= 0xc4ceb9fe1a85ec53ULL;
	return x ^ (x >> 33U);
}

// the value of key, or -1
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

// ==== the solver

// (A, x, y): some path from x to y derives A
typedef struct {
	int32_t A;
	int64_t x, y;
} Fact;

// The facts of a graph with n nodes under rules A -> eps, A -> B and A -> B C
// over symbols, with their values. An edge is a fact of its terminal. A fact
// whose value grew is queued, and when taken from the queue it passes its
// whole value on through every rule it is B or C of.
typedef struct {
	int64_t n, symbols;
	// the values' group; a value's size; scratch for two elements; the value
	// of the empty path
	Group *G;
	size_t size;
	char *tmp, *unit;
	// the rules; per symbol B the rules A -> B, and whether it is the first
	// or second symbol of some A -> B C; the lists of the rules A -> B C,
	// found by (B, C)
	const LAGraph_rule_WCNF *rules;
	List *as_only, *pairs;
	bool *first, *second;
	Map pair_index;
	// the facts with a value each, found by (A, x, y); per node the facts from
	// it of a second symbol and to it of a first one; the queue
	int64_t nf, fcap;
	Fact *facts;
	bool *queued;
	char *values;
	Map index;
	List *from, *to, queue;
	bool oom;
} Solver;

#define VALUE(s, f) ((void *)((s)->values + ((size_t)(f) * (s)->size)))

// ---- values: the coset off + H of the elements of a fact's paths, H
// (sub_size bytes) followed by off

static char *off(const Solver *s, const void *v) {
	return (char *)v + s->G->sub_size;
}

// v := {e}
static void coset_point(const Solver *s, void *v, const void *e) {
	memset(v, 0, s->G->sub_size);
	memmove(off(s, v), e, s->G->elem_size);
}

// H(v) += H(a); true if it grew
static bool insert_all(const Solver *s, void *v, const void *a) {
	Group *G = s->G;
	bool grew = false;
	for (int64_t i = 0; i < G->sub.rank(G, a); i++) {
		grew |= G->sub.insert(G, v, G->sub.generator(G, a, i));
	}
	return grew;
}

// v := p + H(a) + H(b) (b may be NULL) when fresh (v holds nothing yet), else
// v |= that: p - off(v) and the generators go into H(v); true if v grew
static bool coset_join(const Solver *s, void *v, bool fresh, const void *p,
					   const void *a, const void *b) {
	Group *G = s->G;
	char *d = s->tmp + G->elem_size;
	bool grew = true;
	if (fresh) {
		coset_point(s, v, p);
	} else {
		G->neg(G, d, off(s, v));
		G->add(G, d, p, d);
		grew = G->sub.insert(G, v, d);
	}
	grew |= insert_all(s, v, a);
	return (b && insert_all(s, v, b)) || grew;
}

// true if e is in v: e - off(v) in H(v)
static bool coset_contains(const Solver *s, const void *v, const void *e) {
	Group *G = s->G;
	G->neg(G, s->tmp, off(s, v));
	G->add(G, s->tmp, e, s->tmp);
	return G->sub.contains(G, v, s->tmp);
}

// ---- facts

static uint64_t fact_key(const Solver *s, int32_t A, int64_t x, int64_t y) {
	return ((((uint64_t)A * (uint64_t)s->n) + (uint64_t)x) * (uint64_t)s->n) +
		   (uint64_t)y + 1;
}

// the fact (A, x, y), or -1
static int64_t find(const Solver *s, int32_t A, int64_t x, int64_t y) {
	return map_get(&s->index, fact_key(s, A, x, y));
}

static uint64_t pair_key(const Solver *s, int32_t B, int32_t C) {
	return ((uint64_t)B * (uint64_t)s->symbols) + (uint64_t)C + 1;
}

// the rules A -> B C, or NULL
static const List *rules_of(const Solver *s, int32_t B, int32_t C) {
	const int64_t l = map_get(&s->pair_index, pair_key(s, B, C));
	return l < 0 ? NULL : &s->pairs[l];
}

// the fact (A, x, y), new (fresh) if absent; -1 out of memory
static int64_t fact_get(Solver *s, int32_t A, int64_t x, int64_t y, bool *fresh) {
	int64_t f = find(s, A, x, y);
	*fresh = f < 0;
	if (f >= 0) {
		return f;
	}
	if (s->nf == s->fcap) {
		const int64_t cap = s->fcap ? 2 * s->fcap : 1024;
		if (!resize((void **)&s->facts, cap, sizeof(Fact)) ||
			!resize((void **)&s->queued, cap, sizeof(bool)) ||
			!resize((void **)&s->values, cap, s->size)) {
			s->oom = true;
			return -1;
		}
		s->fcap = cap;
	}
	f = s->nf++;
	s->facts[f] = (Fact){A, x, y};
	s->queued[f] = false;
	s->oom |= !map_put(&s->index, fact_key(s, A, x, y), f) ||
			  (s->second[A] && !list_push(&s->from[x], f)) ||
			  (s->first[A] && !list_push(&s->to[y], f));
	return s->oom ? -1 : f;
}

static void queue(Solver *s, int64_t f, bool grew) {
	if (grew && !s->queued[f]) {
		s->queued[f] = true;
		s->oom |= !list_push(&s->queue, f);
	}
}

// (A, x, y) |= a, a value not of a fact
static void join(Solver *s, int32_t A, int64_t x, int64_t y, const void *a) {
	bool fresh;
	const int64_t f = fact_get(s, A, x, y, &fresh);
	if (f >= 0) {
		queue(s, f, coset_join(s, VALUE(s, f), fresh, off(s, a), a, NULL));
	}
}

// (A, x, z) |= the value of fact fa, or with fb >= 0 that of fa . that of fb
static void derive(Solver *s, int32_t A, int64_t x, int64_t z, int64_t fa,
				   int64_t fb) {
	bool fresh;
	const int64_t f = fact_get(s, A, x, z, &fresh); // may move the values
	if (f < 0) {
		return;
	}
	const void *a = VALUE(s, fa), *b = fb < 0 ? NULL : VALUE(s, fb);
	const void *p = off(s, a);
	if (b) { // the sums of the elements of a and b
		s->G->add(s->G, s->tmp, p, off(s, b));
		p = s->tmp;
	}
	queue(s, f, coset_join(s, VALUE(s, f), fresh, p, a, b));
}

static void solver_free(Solver *s) {
	for (int64_t f = 0; f < s->nf; f++) {
		s->G->sub.free(s->G, VALUE(s, f));
	}
	free(s->tmp);
	free(s->unit);
	lists_free(s->as_only, s->symbols);
	lists_free(s->pairs, (int64_t)s->pair_index.used);
	free(s->first);
	free(s->second);
	free(s->pair_index.key);
	free(s->pair_index.val);
	lists_free(s->from, s->n);
	lists_free(s->to, s->n);
	free(s->facts);
	free(s->queued);
	free(s->values);
	free(s->index.key);
	free(s->index.val);
	free(s->queue.v);
}

// a solver over n nodes and symbols [0, symbols), with the rules A -> eps
// applied; false out of memory
static bool solver_init(Solver *s, int64_t n, int64_t symbols,
						const LAGraph_rule_WCNF *rules, int64_t count, Group *G) {
	*s = (Solver){.n = n,
				  .symbols = symbols,
				  .G = G,
				  .size = G->sub_size + G->elem_size,
				  .rules = rules};
	s->tmp = malloc(2 * G->elem_size);
	s->unit = malloc(s->size);
	s->as_only = calloc(symbols, sizeof(List));
	s->pairs = calloc(count + 1, sizeof(List));
	s->first = calloc(symbols, sizeof(bool));
	s->second = calloc(symbols, sizeof(bool));
	s->from = calloc(n, sizeof(List));
	s->to = calloc(n, sizeof(List));
	s->oom = !s->tmp || !s->unit || !s->as_only || !s->pairs || !s->first ||
			 !s->second || !s->from || !s->to;
	if (s->oom) {
		return false;
	}
	G->element(G, s->tmp, -1);
	coset_point(s, s->unit, s->tmp);
	for (int64_t r = 0; r < count && !s->oom; r++) {
		const LAGraph_rule_WCNF *u = &rules[r];
		if (u->prod_B >= 0) {
			const uint64_t key = pair_key(s, u->prod_A, u->prod_B);
			int64_t l = map_get(&s->pair_index, key);
			if (l < 0) {
				l = (int64_t)s->pair_index.used;
				s->oom |= !map_put(&s->pair_index, key, l);
			}
			s->oom |= !list_push(&s->pairs[l], r);
			s->first[u->prod_A] = s->second[u->prod_B] = true;
		} else if (u->prod_A >= 0) {
			s->oom |= !list_push(&s->as_only[u->prod_A], r);
		}
	}
	for (int64_t r = 0; r < count && !s->oom; r++) { // A -> eps
		for (int64_t x = 0; rules[r].prod_A < 0 && x < n && !s->oom; x++) {
			join(s, rules[r].nonterm, x, x, s->unit);
		}
	}
	return !s->oom && !G->oom(G);
}

// the rules up to the fixpoint; false out of memory
static bool solver_run(Solver *s) {
	for (int64_t k = 0; k < s->queue.n && !s->oom; k++) {
		const int64_t f = s->queue.v[k];
		const Fact F = s->facts[f];
		s->queued[f] = false;
		for (int64_t i = 0; i < s->as_only[F.A].n; i++) { // A -> F
			derive(s, s->rules[s->as_only[F.A].v[i]].nonterm, F.x, F.y, f, -1);
		}
		// A -> F C and A -> B F, with the facts next to F (the lists may grow
		// meanwhile)
		for (int64_t t = 0; t < s->from[F.y].n; t++) {
			const int64_t g = s->from[F.y].v[t];
			const List *r = rules_of(s, F.A, s->facts[g].A);
			for (int64_t i = 0; r && i < r->n; i++) {
				derive(s, s->rules[r->v[i]].nonterm, F.x, s->facts[g].y, f, g);
			}
		}
		for (int64_t t = 0; t < s->to[F.x].n; t++) {
			const int64_t g = s->to[F.x].v[t];
			const List *r = rules_of(s, s->facts[g].A, F.A);
			for (int64_t i = 0; r && i < r->n; i++) {
				derive(s, s->rules[r->v[i]].nonterm, s->facts[g].x, F.y, g, f);
			}
		}
	}
	return !s->oom && !s->G->oom(s->G);
}

// ==== the hull

// Regroups the rules to the left: A -> B C, with C used only there and only
// C -> D E, becomes A -> C E with C -> B D, the same words. Facts of a C
// between two unbounded parts, as E_i in S -> A_i E_i, E_i -> S G_i,
// G_i -> B_i S (E_i: S )_i S), are many; regrouped, S -> G_i S,
// G_i -> E_i B_i, E_i -> A_i S, the inner C holds a matched (_i S )_i. The
// counts of rules and uses stay as they are. False out of memory.
static bool regroup(LAGraph_rule_WCNF *rules, int64_t count, int64_t symbols) {
	int64_t *defs = calloc(symbols, sizeof(int64_t)),
			*uses = calloc(symbols, sizeof(int64_t)),
			*def = malloc(symbols * sizeof(int64_t));
	const bool ok = defs && uses && def;
	for (int64_t r = 0; r < count && ok; r++) {
		const LAGraph_rule_WCNF *u = &rules[r];
		defs[u->nonterm]++;
		def[u->nonterm] = r;
		uses[u->prod_A >= 0 ? u->prod_A : 0] += u->prod_A >= 0;
		uses[u->prod_B >= 0 ? u->prod_B : 0] += u->prod_B >= 0;
	}
	for (bool moved = ok; moved;) {
		moved = false;
		for (int64_t r = 0; r < count; r++) {
			LAGraph_rule_WCNF *u = &rules[r];
			const int32_t C = u->prod_B;
			if (C < 0 || C == u->nonterm || C == 0 || defs[C] != 1 || uses[C] != 1 ||
				rules[def[C]].prod_B < 0) {
				continue;
			}
			LAGraph_rule_WCNF *d = &rules[def[C]];
			const int32_t B = u->prod_A, D = d->prod_A, E = d->prod_B;
			*u = (LAGraph_rule_WCNF){u->nonterm, C, E, 0};
			*d = (LAGraph_rule_WCNF){C, B, D, 0};
			moved = true;
		}
	}
	free(defs);
	free(uses);
	free(def);
	return ok;
}

// steps 1 and 3: the edges into the solver and the solver run, on the
// vertices, or with cls on the classes (x -> y becomes cls[x] -> cls[y] with
// element pi(x) + e - pi(y)); false out of memory
static bool solve(Solver *s, const Edge *edges, int64_t count, const int64_t *label,
				  const int64_t *cls, const char *pi) {
	Group *G = s->G;
	const size_t E = G->elem_size;
	char *e = malloc(E), *t = malloc(E), *value = malloc(s->size);
	bool ok = e && t && value;
	for (int64_t k = 0; k < count && ok; k++) {
		int64_t x = (int64_t)edges[k].start, y = (int64_t)edges[k].end;
		G->element(G, e, label[edges[k].label]);
		if (cls) {
			G->add(G, e, pi + (x * E), e);
			G->neg(G, t, pi + (y * E));
			G->add(G, e, e, t);
			x = cls[x];
			y = cls[y];
		}
		coset_point(s, value, e);
		join(s, edges[k].label, x, y, value);
	}
	free(e);
	free(t);
	free(value);
	return ok && solver_run(s);
}

// step 2: a vertex r in no class yet roots a new one, the y with facts
// (Start, r, y) and (Start, y, r); a path of (Start, r, y) gives pi(y).
// Returns the classes' count, -1 out of memory.
static int64_t find_classes(const Solver *v, int64_t *cls, char *pi) {
	Group *G = v->G;
	int64_t K = 0;
	List *out = calloc(v->n, sizeof(List)); // per node the facts (Start, x, y)
	bool ok = out != NULL;
	for (int64_t f = 0; f < v->nf && ok; f++) {
		ok = v->facts[f].A != 0 || list_push(&out[v->facts[f].x], f);
	}
	for (int64_t x = 0; x < v->n; x++) {
		cls[x] = -1;
	}
	for (int64_t r = 0; r < v->n && ok; r++) {
		if (cls[r] >= 0) {
			continue;
		}
		cls[r] = K; // also without a fact (Start, r, r)
		G->element(G, pi + (r * G->elem_size), -1);
		for (int64_t t = 0; t < out[r].n; t++) {
			const int64_t f = out[r].v[t], y = v->facts[f].y;
			if (cls[y] < 0 && find(v, 0, y, r) >= 0) {
				cls[y] = K;
				memcpy(pi + (y * G->elem_size), off(v, VALUE(v, f)), G->elem_size);
			}
		}
		K++;
	}
	lists_free(out, v->n);
	return ok ? K : -1;
}

// step 4: the pairs (x, y), x != y, of the facts (Start, x, y) of v, with
// pi(x) - pi(y) in the value of (Start, cls[x], cls[y]) of c
static GrB_Info keep_pairs(GrB_Matrix accepted, const Solver *v, const Solver *c,
						   const int64_t *cls, const char *pi) {
	GrB_Info info = GrB_SUCCESS;
	Group *G = c->G;
	const size_t E = G->elem_size;
	char *e = malloc(E);
	if (!e) {
		return GrB_OUT_OF_MEMORY;
	}
	for (int64_t f = 0; f < v->nf; f++) {
		const Fact F = v->facts[f];
		if (F.A != 0 || F.x == F.y) {
			continue;
		}
		const int64_t q = find(c, 0, cls[F.x], cls[F.y]);
		G->neg(G, e, pi + (F.y * E));
		G->add(G, e, pi + (F.x * E), e);
		if (coset_contains(c, VALUE(c, q), e)) {
			GRB_TRY(GrB_Matrix_setElement_BOOL(accepted, true, (GrB_Index)F.x,
											   (GrB_Index)F.y));
		}
	}
	GRB_TRY(GrB_Matrix_wait(accepted, GrB_MATERIALIZE));
cleanup:
	free(e);
	return info;
}

// The kept pairs of a graph with n vertices: edges labelled with terminal
// symbols, label[t] the free label of terminal t (or -1), m labels; plain
// rules A -> eps, A -> B and A -> B C over symbols, Start = 0.
static GrB_Info grammar_hull(GrB_Matrix *accepted, int64_t n, const Edge *edges,
							 int64_t ne, const int64_t *label, int64_t m,
							 const LAGraph_rule_WCNF *grammar, int64_t nr) {
	GrB_Info info = GrB_SUCCESS;
	int64_t symbols = 1; // the largest symbol + 1
	for (int64_t r = 0; r < nr; r++) {
		const LAGraph_rule_WCNF *u = &grammar[r];
		const int32_t top[] = {u->nonterm, u->prod_A, u->prod_B};
		for (int t = 0; t < 3; t++) {
			symbols = top[t] >= symbols ? top[t] + 1 : symbols;
		}
	}
	for (int64_t k = 0; k < ne; k++) {
		symbols = edges[k].label >= symbols ? edges[k].label + 1 : symbols;
	}
	LAGraph_rule_WCNF *rules = malloc((nr + 1) * sizeof(LAGraph_rule_WCNF));
	// the vertices with witnesses, the classes with hulls
	Group *gv = gf2_group(m, 0), *gc = gf2_group(m, m);
	Solver v = {0}, c = {0};
	int64_t *cls = malloc(n * sizeof(int64_t));
	char *pi = gv ? malloc(n * gv->elem_size) : NULL;
	*accepted = NULL;
	if (!rules || !gv || !gc || !cls || !pi) {
		info = GrB_OUT_OF_MEMORY;
		goto cleanup;
	}
	memcpy(rules, grammar, nr * sizeof(LAGraph_rule_WCNF));
	if (!regroup(rules, nr, symbols) ||
		!solver_init(&v, n, symbols, rules, nr, gv) ||
		!solve(&v, edges, ne, label, NULL, NULL)) {
		info = GrB_OUT_OF_MEMORY;
		goto cleanup;
	}

	const int64_t K = find_classes(&v, cls, pi);

	if (K < 0 || !solver_init(&c, K, symbols, rules, nr, gc) ||
		!solve(&c, edges, ne, label, cls, pi)) {
		info = GrB_OUT_OF_MEMORY;
		goto cleanup;
	}

	GRB_TRY(GrB_Matrix_new(accepted, GrB_BOOL, n, n));
	GRB_TRY(keep_pairs(*accepted, &v, &c, cls, pi));

cleanup:
	if (info != GrB_SUCCESS) {
		GrB_Matrix_free(accepted);
	}
	if (v.G) {
		solver_free(&v);
	}
	if (c.G) {
		solver_free(&c);
	}
	gf2_group_free(gv);
	gf2_group_free(gc);
	free(rules);
	free(cls);
	free(pi);
	return info;
}

// ==== the side

GrB_Info parity_hull(GrB_Matrix *hull, const IdrGraph *graph, bool alpha) {
	GrB_Info info = GrB_SUCCESS;
	const bool has_normal = graph->normal != NULL;
	MRGrammar_t gr = alpha ? get_alpha_grammar(IDR_DEFAULT, graph->n_par,
											   graph->n_bra, has_normal, 0)
						   : get_beta_grammar(IDR_DEFAULT, graph->n_par,
											  graph->n_bra, has_normal);
	const int64_t N = gr.nonterms_count, T = gr.terms_count;
	const int64_t base = alpha ? 2 * graph->n_par : 0;
	const int64_t m = alpha ? graph->n_bra : graph->n_par;
	GrB_Matrix *adj = NULL;
	int32_t *straight = NULL;
	int64_t *label = NULL, nr = 0, ne = 0;
	LAGraph_rule_WCNF *rules = NULL;
	Edge *edges = NULL;
	GrB_Index *rows = NULL, *cols = NULL, all = 0, most = 0, nz = 0;
	if (!gr.rules) {
		return GrB_OUT_OF_MEMORY;
	}

	// the rules, the indexed ones expanded
	for (int64_t r = 0; r < gr.rules_count; r++) {
		nr += gr.rules[r].indexed_count ? gr.rules[r].indexed_count : 1;
	}
	rules = malloc((nr + 1) * sizeof(LAGraph_rule_WCNF));
	straight = build_grammar_to_straight_map(&gr.config, T, graph->n_par,
											 graph->n_bra, gr.k);
	label = malloc((N + T) * sizeof(int64_t));
	if (!rules || !straight || !label) {
		info = GrB_OUT_OF_MEMORY;
		goto cleanup;
	}
	nr = 0;
	for (int64_t r = 0; r < gr.rules_count; r++) {
		const LAGraph_rule_EWCNF *u = &gr.rules[r];
		for (int32_t i = 0; i < (u->indexed_count ? (int32_t)u->indexed_count : 1);
			 i++) {
			const int32_t in = u->indexed & LAGraph_EWNCF_INDEX_NONTERM ? i : 0,
						  ia = u->indexed & LAGraph_EWNCF_INDEX_PROD_A ? i : 0,
						  ib = u->indexed & LAGraph_EWNCF_INDEX_PROD_B ? i : 0;
			rules[nr++] = (LAGraph_rule_WCNF){
				u->nonterm + in, u->prod_A < 0 ? -1 : u->prod_A + ia,
				u->prod_B < 0 ? -1 : u->prod_B + ib, 0};
		}
	}

	// the edges, labelled with the grammar's terminals, and their free labels
	GRB_TRY(idr_graph_collect_matrices(
		&adj, graph, 0, idr_grammar_plain_count(&gr, graph), &gr.config, gr.k));
	for (int64_t A = 0; A < N + T; A++) {
		const int64_t l = A < N ? -1 : straight[A - N] - base;
		label[A] = l >= 0 && l < 2 * m ? l % m : -1;
	}
	for (int64_t t = 0; t < T; t++) {
		GRB_TRY(GrB_Matrix_nvals(&nz, adj[t]));
		all += nz;
		most = nz > most ? nz : most;
	}
	edges = malloc((all + 1) * sizeof(Edge));
	rows = malloc((most + 1) * sizeof(GrB_Index));
	cols = malloc((most + 1) * sizeof(GrB_Index));
	if (!edges || !rows || !cols) {
		info = GrB_OUT_OF_MEMORY;
		goto cleanup;
	}
	for (int64_t t = 0; t < T; t++) {
		nz = most;
		GRB_TRY(GrB_Matrix_extractTuples_BOOL(rows, cols, NULL, &nz, adj[t]));
		for (GrB_Index k = 0; k < nz; k++) {
			edges[ne++] = (Edge){rows[k], (int32_t)(N + t), cols[k]};
		}
	}

	GRB_TRY(grammar_hull(hull, (int64_t)graph->n, edges, ne, label, m, rules, nr));

cleanup:
	free((void *)adj);
	free(straight);
	free(label);
	free(rules);
	free(edges);
	free(rows);
	free(cols);
	grammar_free(&gr);
	return info;
}
