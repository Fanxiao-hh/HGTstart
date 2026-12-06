/* Compatibility facade. One parsed graph serves rooting, nesting and metrics. */
#include "phylo.h"
#include <stdio.h>
#include <stdlib.h>
void newick_init(NewickTree *t) {
    t->phy = NULL;
    t->newick_tree = NULL;
    sv_init(&t->edges);
    sm_init(&t->nsupports);
    sm_init(&t->node_mark);
    dm_init(&t->node_branch);
    dm_init(&t->mark_branch);
    sv_init(&t->upper_lower);
}
void newick_parse(NewickTree *t, const char *s) {
    char error[128];
    t->phy = phy_parse(s, error, sizeof(error));
    if (!t->phy)
        fprintf(stderr, "[ERROR] tree: %s\n", error);
}
void newick_bipartitions(NewickTree *t, const char *q, StrVec *out) {
    if (t->phy)
        phy_splits(t->phy, q, out);
}
void newick_free(NewickTree *t) {
    phy_free(t->phy);
    free(t->newick_tree);
    sv_free(&t->edges);
    sm_free(&t->nsupports);
    sm_free(&t->node_mark);
    dm_free(&t->node_branch);
    dm_free(&t->mark_branch);
    sv_free(&t->upper_lower);
}
