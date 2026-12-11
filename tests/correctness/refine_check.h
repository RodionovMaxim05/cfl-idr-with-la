// Checks of the refinement steps: pair counts on test graphs, and soundness against
// a brute-force search of interleaved Dyck paths on random graphs.
#pragma once

#undef NDEBUG
#include <string.h>
#include <unistd.h>

#include "utils.h"

static size_t over_pairs(const char *path, const IdrRefineOptions *o, Pair **out) {
	IdrGraph graph = {0};
	assert(parse_graph(&graph, path) == GrB_SUCCESS);
	GrB_Matrix result = NULL;
	assert(idr_get_over_approx_refined(&result, &graph, IDR_ALL, NULL, false, true,
									   o) == GrB_SUCCESS);
	size_t n = extract_pairs(result, out), k = 0;
	for (size_t i = 0; i < n; i++)
		if ((*out)[i].row != (*out)[i].col)
			(*out)[k++] = (*out)[i];
	GrB_Matrix_free(&result);
	idr_graph_free(&graph);
	return k;
}

static void check_count(const char *folder, const IdrRefineOptions *o,
						size_t expected) {
	char path[1024];
	snprintf(path, sizeof path, "%s/%s/graph.g", TEST_DATA_DIR, folder);
	Pair *res = NULL;
	size_t n = over_pairs(path, o, &res);
	free(res);
	if (n != expected) {
		fprintf(stderr, "%s: %zu pairs, expected %zu\n", folder, n, expected);
		assert(false);
	}
}

enum { RN = 7, RM = 13, RL = 2, DEPTH = 4, STACKS = 81 /* (RL + 1) ^ DEPTH */ };
typedef struct {
	int u, v, kind, lab; // kind: 0 op, 1 cp, 2 ob, 3 cb, 4 normal
} REdge;

static int step(int s, bool pop, int lab) {
	int d = 0;
	for (int t = s; t; t /= RL + 1)
		d++;
	if (!pop)
		return d < DEPTH ? s * (RL + 1) + lab : -1;
	return s && s % (RL + 1) == lab ? s / (RL + 1) : -1;
}

static bool reachable(const REdge *e, int src, int t) {
	static char seen[RN][STACKS][STACKS];
	static int queue[RN * STACKS * STACKS][3];
	memset(seen, 0, sizeof seen);
	int qh = 0, qt = 0;
	seen[src][0][0] = 1;
	queue[qt][0] = src, queue[qt][1] = 0, queue[qt++][2] = 0;
	while (qh < qt) {
		int v = queue[qh][0], p = queue[qh][1], b = queue[qh++][2];
		if (v == t && !p && !b)
			return true;
		for (int i = 0; i < RM; i++) {
			if (e[i].u != v)
				continue;
			int k = e[i].kind;
			int np = k < 2 ? step(p, k == 1, e[i].lab) : p;
			int nb = k == 2 || k == 3 ? step(b, k == 3, e[i].lab) : b;
			if (np < 0 || nb < 0 || seen[e[i].v][np][nb])
				continue;
			seen[e[i].v][np][nb] = 1;
			queue[qt][0] = e[i].v, queue[qt][1] = np, queue[qt++][2] = nb;
		}
	}
	return false;
}

static void check_random(const IdrRefineOptions *o, int n_options, int graphs) {
	static const char *names[5] = {"op_i", "cp_i", "ob_i", "cb_i", "normal"};
	srand(12345);
	char path[] = "refine_random_XXXXXX";
	int fd = mkstemp(path);
	assert(fd >= 0);
	close(fd);
	for (int gi = 0; gi < graphs; gi++) {
		REdge e[RM];
		FILE *f = fopen(path, "w");
		for (int i = 0; i < RM; i++) {
			e[i] = (REdge){rand() % RN, rand() % RN, i < 4 ? i : rand() % 5,
						   1 + rand() % RL};
			if (e[i].kind == 4)
				fprintf(f, "%d %d normal\n", e[i].u, e[i].v);
			else
				fprintf(f, "%d %d %s %d\n", e[i].u, e[i].v, names[e[i].kind],
						e[i].lab);
		}
		fclose(f);
		for (int c = 0; c < n_options; c++) {
			Pair *res = NULL;
			size_t n = over_pairs(path, &o[c], &res);
			for (int s = 0; s < RN; s++)
				for (int t = 0; t < RN; t++) {
					Pair p = {(GrB_Index)s, (GrB_Index)t};
					assert(s == t || !reachable(e, s, t) ||
						   bsearch(&p, res, n, sizeof(Pair), cmp_pair));
				}
			free(res);
		}
	}
	unlink(path);
}
