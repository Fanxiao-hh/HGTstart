#ifndef PHYLO_H
#define PHYLO_H
#include "nestedin13.h"
/* Branch lengths and support belong to unrooted edges, never vertex labels. */
typedef struct {
    char *label;
    int leaf;
} PNode;
typedef struct {
    int u, v;
    double length, support;
    char *support_text;
    int active, known;
} PEdge;
typedef struct {
    int edge, node;
    double offset, ad;
} PRoot;
typedef struct Phylo {
    PNode *nodes;
    PEdge *edges;
    int n, ne, ntip, *tips;
    double *dist;
    int *hops; /* shared by rooting, direction, and distance metrics */
    PRoot *roots;
    int nr, best;
    double best_ad, relative_window;
    char status[96];
    int lengths_ok;
} Phylo;
typedef struct RootOptionsTag {
    const char *method, *outgroup;
    double window;
} RootOptions;
Phylo *phy_parse(const char *text, char *error, size_t size);
Phylo *phy_parse_nesting_input(const char *text, char *error, size_t size);
void phy_free(Phylo *t);
void phy_root(Phylo *t, const RootOptions *opts);
int phy_find(const Phylo *t, const char *label);
double phy_distance(const Phylo *t, const char *a, const char *b);
void phy_splits(Phylo *t, const char *query, StrVec *out);
char *phy_newick(const Phylo *t, int root_index);
/* Returns role conditional on a single-transfer nesting interpretation. */
int phy_direction(Phylo *t, Taxonomy *tax, const char *query, const StrVec *partner,
                  const StrVec *host, double cutoff, char **metadata);
const char *tax_canonical(const Taxonomy *t, const char *id);
int tax_path(const Taxonomy *t, const char *label, StrVec *path);
#endif
