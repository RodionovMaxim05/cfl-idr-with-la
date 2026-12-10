#include "refine_check.h"

int main(void) {
	char msg[LAGRAPH_MSG_LEN];
	LAGraph_Init(msg);
	IdrRefineOptions o[2] = {{.parity_hull = true},
							 {.tree_automata = true, .parity_hull = true}};
	check_count("figure11", &o[0], 7);
	check_count("fakebanker", &o[0], 258);
	check_count("zertsecurity", &o[0], 826);
	check_random(o, 2, 300);
	LAGraph_Finalize(msg);
	return 0;
}
