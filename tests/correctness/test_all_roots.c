#include "refine_check.h"

int main(void) {
	char msg[LAGRAPH_MSG_LEN];
	LAGraph_Init(msg);
	IdrRefineOptions o[3] = {
		{.all_roots = true},
		{.tree_automata = true, .all_roots = true},
		{.tree_automata = true, .parity_hull = true, .all_roots = true}};
	check_count("figure11", &o[0], 6);
	check_count("fakebanker", &o[0], 252);
	check_count("zertsecurity", &o[0], 799);
	check_count("fakebanker", &o[1], 251);
	check_count("zertsecurity", &o[1], 797);
	check_random(o, 3, 300);
	LAGraph_Finalize(msg);
	return 0;
}
