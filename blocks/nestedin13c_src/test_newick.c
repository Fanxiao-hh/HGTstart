/* test_newick.c — skeleton harness: parse one tree, print bipartitions. */
#include "nestedin13.h"
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

static char *read_first_line(const char *path){
    FILE *f = fopen(path, "r");
    if(!f) return NULL;
    char *line = NULL; size_t cap = 0;
    if(getline(&line, &cap, f) < 0){ free(line); fclose(f); return NULL; }
    fclose(f);
    /* strip trailing newline */
    size_t l = strlen(line);
    while(l && (line[l-1]=='\n' || line[l-1]=='\r')) line[--l]='\0';
    return line;
}

int main(int argc, char **argv){
    if(argc < 2){ fprintf(stderr, "usage: %s <treefile>\n", argv[0]); return 1; }
    const char *path = argv[1];
    char *line = read_first_line(path);
    if(!line){ fprintf(stderr, "cannot read %s\n", path); return 1; }

    NewickTree t; newick_init(&t);
    newick_parse(&t, line);

    fprintf(stderr, "edges=%zu nsupports=%zu node_mark=%zu mark_branch=%zu\n",
            t.edges.len, sm_size(&t.nsupports), sm_size(&t.node_mark), dm_size(&t.mark_branch));

    /* query from filename: up to first ".tree"/".tre"/"." */
    const char *base = strrchr(path, '/'); base = base ? base+1 : path;
    char *query = strdup(base);
    char *p = strstr(query, ".tree"); if(p) *p='\0';
    else { p = strstr(query, ".tre"); if(p) *p='\0'; else { p = strchr(query,'.'); if(p) *p='\0'; } }

    StrVec bps; sv_init(&bps);
    newick_bipartitions(&t, query, &bps);
    printf("query=%s\n", query);
    for(size_t i=0; i<bps.len; i++) printf("%s\n", bps.items[i]);

    sv_free(&bps);
    newick_free(&t);
    free(line); free(query);
    return 0;
}
