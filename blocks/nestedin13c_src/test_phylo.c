#include "phylo.h"
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
int main(int argc, char **argv) {
    if (argc < 2)
        return 2;
    FILE *f = fopen(argv[1], "r");
    if (!f)
        return 2;
    char *s = NULL;
    size_t cap = 0;
    getline(&s, &cap, f);
    fclose(f);
    char err[128];
    Phylo *t = phy_parse(s, err, sizeof(err));
    free(s);
    if (!t) {
        puts(err);
        return 1;
    }
    RootOptions ro = {argc > 2 ? argv[2] : "mad", argc > 3 ? argv[3] : NULL, 0.05};
    phy_root(t, &ro);
    printf("ROOT\t%s\t%.12g\t%d\n", t->status, t->best_ad, t->nr);
    for (int k = 0; k < t->nr; k++) {
        char *s = phy_newick(t, k);
        printf("TREE\t%.12g\t%s\n", t->roots[k].ad, s);
        free(s);
    }
    for (int i = 0; i < t->ntip; i++)
        for (int j = i + 1; j < t->ntip; j++)
            printf("DIST\t%s\t%s\t%.12g\n", t->nodes[t->tips[i]].label, t->nodes[t->tips[j]].label,
                   t->dist[t->tips[i] * t->n + t->tips[j]]);
    if (argc > 4) {
        Taxonomy tax;
        tax_init(&tax);
        tax_load_nodes(&tax, argv[4]);
        StrVec q, p;
        sv_init(&q);
        sv_init(&p);
        const char *query = NULL;
        for (int i = 0; i < t->ntip; i++) {
            const char *s = t->nodes[t->tips[i]].label;
            if (strstr(s, "--q@@"))
                query = s;
            else if (strstr(s, "Host--"))
                sv_push(&q, s);
            else if (strstr(s, "Donor--"))
                sv_push(&p, s);
        }
        char *meta = NULL;
        int role = phy_direction(t, &tax, query, &p, &q, 70, &meta);
        printf("DIRECTION\t%d\t%s\n", role, meta);
        free(meta);
        sv_free(&q);
        sv_free(&p);
        tax_free(&tax);
    }
    phy_free(t);
    return 0;
}
