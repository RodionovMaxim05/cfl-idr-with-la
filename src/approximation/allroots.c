// All-roots refinement (allroots.h) over the grammar's alpha and beta sides.
//
// The items of a side are the entries of its symbols' matrices: LAGraph's reach for
// a nonterminal, the graph's label matrix for a terminal (an item is an edge). The
// steps a -> b c, a -> b and a -> eps between the items are those of the rules:
// the binary ones from build_binary_index (extract_edges), which unfolds the
// indexed families and patterns. A pass runs LANES pairs as bit lanes over them:
// D(item) holds the lanes deriving the item inside their own edges (bottom-up),
// C(item) the lanes needing it for their pair (top-down), used(e) the lanes whose
// derivations use the edge e.
#include "allroots.h"

#include <stdint.h>
#include <stdlib.h>
#include <string.h>

#include "grammar/grammar_analysis_utils.h"
#include "idr_graph.h"
#include "internal/grb_utils.h"
#include "mutual_refinement.h"
#include "utils/extract_edges.h"

#define LANES 64

// one bit per pair
typedef uint64_t Lanes;

// a -> b c; a -> b when c < 0; a -> eps when b < 0
typedef struct {
	int32_t a, b, c;
} Step;

// The graph's label matrices end to end, shared by both sides: the edges of mat[i]
// get the ids base[i] .. base[i + 1] - 1, in the order of the matrix.
typedef struct {
	GrB_Matrix *mat;
	size_t *base;
	size_t n;
} Edges;

// One side: its items, the steps between them, and the root item of each candidate.
// The items of symbol s are first[s] .. first[s + 1], in the order of its matrix.
typedef struct {
	size_t items;
	size_t *first;
	int64_t *edge; // the edge of a terminal item, else -1
	int32_t *root; // the item S(x, y) of each candidate, else -1
	Step *step;
	size_t steps, cap;
	size_t *body, *head;		// per item, the offsets of its steps in ...
	int32_t *body_of, *head_of; // ... the steps by body item and by head item
} Side;

static void side_free(Side *s) {
	free(s->first);
	free(s->edge);
	free(s->root);
	free(s->step);
	free(s->body);
	free(s->head);
	free(s->body_of);
	free(s->head_of);
}

// The steps by head item, or by body item; a -> eps is under the extra item
// s->items, which holds all lanes.
static GrB_Info index_steps(const Side *s, bool by_head, size_t **off,
							int32_t **ids) {
	const size_t n = s->items + 1;
	*off = calloc(n + 1, sizeof(size_t));
	*ids = malloc((2 * s->steps + 1) * sizeof(int32_t));
	if (!*off || !*ids) {
		return GrB_OUT_OF_MEMORY;
	}
	for (int round = 0; round < 2; round++) { // count, then place
		for (size_t p = 0; p < s->steps; p++) {
			const Step st = s->step[p];
			int32_t key[2] = {st.a, -1};
			if (!by_head) {
				key[0] = st.b < 0 ? (int32_t)s->items : st.b;
				key[1] = st.c == st.b ? -1 : st.c;
			}
			for (int t = 0; t < 2; t++) {
				if (key[t] >= 0 && round == 0) {
					(*off)[key[t]]++;
				} else if (key[t] >= 0) {
					(*ids)[--(*off)[key[t]]] = (int32_t)p;
				}
			}
		}
		for (size_t i = 1; round == 0 && i <= n; i++) {
			(*off)[i] += (*off)[i - 1];
		}
	}
	return GrB_SUCCESS;
}

static GrB_Info add_step(Side *s, int32_t a, int32_t b, int32_t c) {
	if (a < 0) {
		return GrB_SUCCESS;
	}
	if (s->steps == s->cap) {
		s->cap = (2 * s->cap) + 64;
		Step *grown = realloc(s->step, s->cap * sizeof(Step));
		if (!grown) {
			return GrB_OUT_OF_MEMORY;
		}
		s->step = grown;
	}
	s->step[s->steps++] = (Step){a, b, c};
	return GrB_SUCCESS;
}

// the item a(x, y) of nonterminal a, or -1
static int32_t item(const Side *s, const PathsView *v, int32_t a, GrB_Index x,
					GrB_Index y) {
	GrB_Index p = 0;
	return v[a].open && paths_view_find_elem(&v[a], x, y, &p)
			   ? (int32_t)(s->first[a] + p)
			   : -1;
}

// the side's items and steps; its terminal items point to their edges in g
static GrB_Info side_init(Side *s, const IdrGraph *ig, Edges *g, IdrGrammarType type,
						  bool alpha, const GrB_Index *rows, const GrB_Index *cols,
						  size_t cand) {
	GrB_Info info = GrB_SUCCESS;
	char msg[LAGRAPH_MSG_LEN];
	const bool normal = ig->normal != NULL;
	// the grammars of mutual_refinement_single
	const int64_t plain = idr_grammar_uses_plain_terms(type) &&
								  ig->n_plain > IDR_ALIAS_BASE_TERMS_COUNT
							  ? IDR_ALIAS_BASE_TERMS_COUNT
							  : ig->n_plain;
	MRGrammar_t gr =
		alpha ? get_alpha_grammar(type, ig->n_par, ig->n_bra, normal, plain)
			  : get_beta_grammar(type, ig->n_par, ig->n_bra, normal);
	const int32_t nt = (int32_t)gr.nonterms_count,
				  syms = nt + (int32_t)gr.terms_count;
	GrB_Matrix *adj = NULL;
	GrB_Matrix *reach = (GrB_Matrix *)calloc(syms, sizeof(GrB_Matrix));
	PathsView *view = calloc(nt, sizeof(PathsView));
	BinaryIndex bi = {0};
	NontermRules *terms = build_grammar_index(&gr);
	GrB_Index most = 0, *xs = NULL, *ys = NULL;
	*s = (Side){0};
	s->first = calloc(syms + 1, sizeof(size_t));
	s->root = malloc((cand + 1) * sizeof(int32_t));
	if (!gr.rules || !reach || !view || !terms || !s->first || !s->root) {
		info = GrB_OUT_OF_MEMORY;
		goto cleanup;
	}
	GRB_TRY(idr_graph_collect_matrices(&adj, ig, gr.nonterms_count,
									   idr_grammar_plain_count(&gr, ig), &gr.config,
									   gr.k));
	GRB_TRY(LAGraph_CFL_reachability_adv(reach, adj, syms, gr.rules, gr.rules_count,
										 msg, OPT_EMPTY | OPT_BLOCK | OPT_PAT));
	GRB_TRY(build_binary_index(&bi, &gr, reach)); // before the views unpack reach
	for (int32_t a = 0; a < syms; a++) { // the items of a: the entries of its matrix
		GrB_Matrix m = a < nt ? reach[a] : adj[a];
		GrB_Index nz = 0;
		if (m) {
			GRB_TRY(GrB_Matrix_nvals(&nz, m));
		}
		s->first[a + 1] = s->first[a] + nz;
		most = nz > most ? nz : most;
		if (m && a < nt) {
			GRB_TRY(paths_view_open(&view[a], m, ig->n));
		}
	}
	s->items = s->first[syms];
	s->edge = malloc((s->items + 1) * sizeof(int64_t));
	xs = malloc((most + 1) * sizeof(GrB_Index));
	ys = malloc((most + 1) * sizeof(GrB_Index));
	if (!s->edge || !xs || !ys) {
		info = GrB_OUT_OF_MEMORY;
		goto cleanup;
	}
	memset(s->edge, 0xff, s->items * sizeof(int64_t));

	// a terminal: its edges, numbered in g, and the steps a(x, y) -> t(x, y) of the
	// rules a -> t (the only unit rules; build_grammar_index of extract_edges)
	for (int32_t t = nt; t < syms; t++) {
		GrB_Index nz = most;
		size_t i = 0;
		if (!adj[t]) {
			continue;
		}
		GRB_TRY(GrB_Matrix_extractTuples_BOOL(xs, ys, NULL, &nz, adj[t]));
		while (g->mat[i] != adj[t]) {
			i++;
		}
		for (GrB_Index e = 0; e < nz; e++) {
			s->edge[s->first[t] + e] = (int64_t)(g->base[i] + e);
		}
		for (int32_t a = 0; a < nt; a++) { // the rules a -> t
			for (int32_t j = 0; j < terms[a].term_count; j++) {
				for (GrB_Index e = 0; terms[a].term_rules[j].term == t && e < nz;
					 e++) {
					GRB_TRY(add_step(s, item(s, view, a, xs[e], ys[e]),
									 (int32_t)(s->first[t] + e), -1));
				}
			}
		}
	}
	for (int64_t r = 0; r < gr.rules_count; r++) { // a(x, x) -> eps
		const LAGraph_rule_EWCNF *u = &gr.rules[r];
		for (uint32_t k = 0;
			 u->prod_A == -1 && k < (u->indexed_count ? u->indexed_count : 1); k++) {
			const int32_t a =
				u->nonterm +
				((u->indexed & LAGraph_EWNCF_INDEX_NONTERM) ? (int32_t)k : 0);
			for (GrB_Index x = 0; a >= 0 && a < nt && x < ig->n; x++) {
				GRB_TRY(add_step(s, item(s, view, a, x, x), -1, -1));
			}
		}
	}
	// a(x, z) -> b(x, y) c(y, z)
	for (int32_t a = 0; a < nt; a++) {
		for (size_t r = bi.offset[a]; r < bi.offset[a + 1]; r++) {
			const PathsView *b = &view[bi.rules[r].B], *c = &view[bi.rules[r].C];
			for (GrB_Index k = 0; b->open && c->open && k < b->nvec; k++) {
				for (GrB_Index p = b->Ap[k]; p < b->Ap[k + 1]; p++) {
					GrB_Index l = 0, h = 0;
					if (!paths_view_find_row_range(c, b->Aj[p], &l, &h)) {
						continue;
					}
					for (GrB_Index q = l; q < h; q++) {
						GRB_TRY(add_step(s, item(s, view, a, b->Ah[k], c->Aj[q]),
										 (int32_t)(s->first[bi.rules[r].B] + p),
										 (int32_t)(s->first[bi.rules[r].C] + q)));
					}
				}
			}
		}
	}
	for (size_t i = 0; i < cand; i++) {
		s->root[i] = item(s, view, NT_START, rows[i], cols[i]);
	}
	GRB_TRY(index_steps(s, false, &s->body, &s->body_of));
	GRB_TRY(index_steps(s, true, &s->head, &s->head_of));
cleanup:
	for (int32_t a = 0; view && a < nt; a++) {
		paths_view_close(&view[a]);
	}
	free(view);
	free_binary_index(&bi);
	free_grammar_index(terms, nt);
	if (adj) {
		for (int64_t t = 0; t < gr.nonterms_count; t++) {
			GrB_free(&adj[t]); // the terminals are the graph's own matrices
		}
		free((void *)adj);
	}
	for (int32_t t = 0; reach && t < syms; t++) {
		GrB_free(&reach[t]);
	}
	free((void *)reach);
	free(xs);
	free(ys);
	grammar_free(&gr);
	return info;
}

// *row |= v; true if any lane is new
static bool grow(Lanes *row, Lanes v) {
	const Lanes n = v & ~*row;
	*row |= n;
	return n != 0;
}

// the items to revisit, first in first out: a ring of n where an item is at most
// once
typedef struct {
	int32_t *ring;
	bool *queued;
	size_t n, head, tail;
} Queue;

static void push(Queue *q, int32_t x) {
	if (!q->queued[x]) {
		q->queued[x] = true;
		q->ring[q->tail] = x;
		q->tail = (q->tail + 1) % q->n;
	}
}

static int32_t pop(Queue *q) {
	const int32_t x = q->ring[q->head];
	q->head = (q->head + 1) % q->n;
	q->queued[x] = false;
	return x;
}

// One backward pass: the lanes of slot r (in occ) see only the edges with bit r
// in E. Sets used, and clears in alive the lanes with no derivation. An item is
// revisited only when one of its steps' items grows.
static GrB_Info pass(const Side *s, size_t first, Lanes occ, const Lanes *E,
					 size_t m, Lanes *used, Lanes *alive) {
	const Lanes ones = ~(Lanes)0;
	const size_t n = s->items + 1;
	// D, C, the queue of the items to revisit and their flags, in one block
	Lanes *D = calloc(n, (2 * sizeof(Lanes)) + sizeof(int32_t) + sizeof(bool));
	if (!D) {
		return GrB_OUT_OF_MEMORY;
	}
	Lanes *C = D + n;
	Queue w = {.ring = (int32_t *)(C + n), .n = n};
	w.queued = (bool *)(w.ring + n);
	for (size_t i = 0; i < s->items; i++) { // a terminal item: its edge
		D[i] = s->edge[i] >= 0 ? E[s->edge[i]] : 0;
		if (D[i]) {
			push(&w, (int32_t)i);
		}
	}
	D[s->items] = ones;
	push(&w, (int32_t)s->items);
	// D: bottom-up, from the bodies to the heads
	while (w.head != w.tail) {
		const int32_t x = pop(&w);
		for (size_t q = s->body[x]; q < s->body[x + 1]; q++) {
			const Step st = s->step[s->body_of[q]];
			if (grow(&D[st.a],
					 st.b < 0 ? ones : D[st.b] & (st.c < 0 ? ones : D[st.c]))) {
				push(&w, st.a);
			}
		}
	}
	for (size_t r = 0; r < LANES; r++) {
		const int32_t id = (occ >> r & 1) ? s->root[first + r] : -1;
		if (id >= 0 && (D[id] >> r & 1)) {
			C[id] |= 1ULL << r;
			push(&w, id);
		} else if ((occ >> r & 1)) {
			*alive &= ~(1ULL << r);
		}
	}
	// C: top-down, from the heads to the bodies
	while (w.head != w.tail) {
		const int32_t x = pop(&w);
		for (size_t q = s->head[x]; q < s->head[x + 1]; q++) {
			const Step st = s->step[s->head_of[q]];
			const Lanes v =
				C[x] & (st.b < 0 ? 0 : D[st.b]) & (st.c < 0 ? ones : D[st.c]);
			if (st.b >= 0 && grow(&C[st.b], v)) {
				push(&w, st.b);
			}
			if (st.c >= 0 && grow(&C[st.c], v)) {
				push(&w, st.c);
			}
		}
	}
	memset(used, 0, m * sizeof(Lanes));
	for (size_t i = 0; i < s->items; i++) {
		if (s->edge[i] >= 0) {
			used[s->edge[i]] |= C[i];
		}
	}
	free(D);
	return GrB_SUCCESS;
}

// The fixpoint E(r) := used_alpha(r) & used_beta(r), LANES pairs at a time, until
// no E shrinks; a dead pair loses its root, so its lane leaves E.
static GrB_Info refine(GrB_Matrix result, size_t m, Side *sides,
					   const GrB_Index *rows, const GrB_Index *cols, size_t cand) {
	GrB_Info info = GrB_SUCCESS;
	Lanes *E = malloc((m + 1) * sizeof(Lanes));
	Lanes *used = malloc((m + 1) * sizeof(Lanes));
	if (!E || !used) {
		info = GrB_OUT_OF_MEMORY;
		goto cleanup;
	}
	for (size_t first = 0; first < cand; first += LANES) {
		Lanes occ = 0;
		for (size_t r = 0; r < LANES && first + r < cand; r++) {
			occ |= 1ULL << r;
		}
		for (size_t e = 0; e < m; e++) {
			E[e] = occ;
		}
		for (bool shrunk = true; shrunk;) {
			Lanes alive = occ;
			shrunk = false;
			for (int k = 0; k < 2;
				 k++) { // Gauss-Seidel: the next side sees the cuts
				GRB_TRY(pass(&sides[k], first, occ, E, m, used, &alive));
				for (size_t e = 0; e < m; e++) {
					shrunk |= (E[e] & ~used[e]) != 0;
					E[e] &= used[e];
				}
			}
			for (size_t r = 0; r < LANES; r++) {
				if ((occ >> r & 1) && !(alive >> r & 1)) {
					GRB_TRY(GrB_Matrix_removeElement(result, rows[first + r],
													 cols[first + r]));
				}
			}
			occ &= alive;
		}
	}
cleanup:
	free(E);
	free(used);
	return info;
}

GrB_Info idr_all_roots(GrB_Matrix result, const IdrGraph *ig, IdrGrammarType type) {
	GrB_Info info = GrB_SUCCESS;
	GrB_Matrix proven = NULL, open = NULL;
	GrB_Index *rows = NULL, *cols = NULL, nz = 0;
	Side sides[2] = {0};
	const size_t labels =
		(2 * (size_t)ig->n_par) + (2 * (size_t)ig->n_bra) + 1 + (size_t)ig->n_plain;
	Edges g = {.mat = (GrB_Matrix *)malloc(labels * sizeof(GrB_Matrix)),
			   .base = calloc(labels + 1, sizeof(size_t))};
	if (!g.mat || !g.base) {
		info = GrB_OUT_OF_MEMORY;
		goto cleanup;
	}
	for (int64_t i = 0; i < ig->n_par; i++) {
		g.mat[g.n++] = ig->open_par[i];
		g.mat[g.n++] = ig->close_par[i];
	}
	for (int64_t i = 0; i < ig->n_bra; i++) {
		g.mat[g.n++] = ig->open_bra[i];
		g.mat[g.n++] = ig->close_bra[i];
	}
	g.mat[g.n++] = ig->normal;
	for (int64_t i = 0; i < ig->n_plain; i++) {
		g.mat[g.n++] = ig->plain[i];
	}
	for (size_t i = 0; i < g.n; i++) {
		GrB_Index e = 0;
		if (g.mat[i]) {
			GRB_TRY(GrB_Matrix_nvals(&e, g.mat[i]));
		}
		g.base[i + 1] = g.base[i] + e;
	}

	// candidates: the pairs the under-approximation (Dyck over both kinds) does not
	// prove
	GRB_TRY(idr_get_under_approx(&proven, ig, false));
	GRB_TRY(GrB_Matrix_new(&open, GrB_BOOL, ig->n, ig->n));
	GRB_TRY(GrB_Matrix_apply(open, proven, NULL, GrB_IDENTITY_BOOL, result,
							 GrB_DESC_RSC));
	GRB_TRY(GrB_Matrix_nvals(&nz, open));
	rows = malloc((nz + 1) * sizeof(GrB_Index));
	cols = malloc((nz + 1) * sizeof(GrB_Index));
	if (!rows || !cols) {
		info = GrB_OUT_OF_MEMORY;
		goto cleanup;
	}
	GRB_TRY(GrB_Matrix_extractTuples_BOOL(rows, cols, NULL, &nz, open));
	if (nz == 0) {
		goto cleanup;
	}

	GRB_TRY(side_init(&sides[0], ig, &g, type, true, rows, cols, nz));
	GRB_TRY(side_init(&sides[1], ig, &g, type, false, rows, cols, nz));
	GRB_TRY(refine(result, g.base[g.n], sides, rows, cols, nz));

cleanup:
	GrB_free(&proven);
	GrB_free(&open);
	free(rows);
	free(cols);
	free((void *)g.mat);
	free(g.base);
	side_free(&sides[0]);
	side_free(&sides[1]);
	return info;
}
