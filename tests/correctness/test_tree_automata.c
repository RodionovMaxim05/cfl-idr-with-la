#include "refine_check.h"

int main(void) {
	char msg[LAGRAPH_MSG_LEN];
	LAGraph_Init(msg);
	IdrRefineOptions o = {.tree_automata = true};
	check_count("figure11", &o, 6);
	check_count("fakebanker", &o, 267);
	check_count("zertsecurity", &o, 892);
	check_random(&o, 1, 300);
	LAGraph_Finalize(msg);
	return 0;
}
