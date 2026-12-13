/* nestedin13c: shared native graph for MAD/outgroup rooting, query-centred
 * nesting, conditional direction assessment, and HGT metrics. See README.md.
 * Raw 12-column output retained; native evidence is joined into the final table.
 */
#ifndef NESTEDIN13C_H
#define NESTEDIN13C_H

#include <stddef.h>
#include <stdint.h>

/* ------------------------------------------------------------------ */
/* Dynamic string buffer                                              */
/* ------------------------------------------------------------------ */
typedef struct {
    char *data;
    size_t len, cap;
} StrBuf;
void sb_init(StrBuf *b);
void sb_append(StrBuf *b, const char *s);
void sb_append_n(StrBuf *b, const char *s, size_t n);
void sb_append_ch(StrBuf *b, char c);
void sb_free(StrBuf *b);
char *sb_detach(StrBuf *b); /* returns data, resets b */

/* ------------------------------------------------------------------ */
/* String vector  (ArrayList<String>)                                 */
/* ------------------------------------------------------------------ */
typedef struct {
    char **items;
    size_t len, cap;
} StrVec;
void sv_init(StrVec *v);
void sv_push(StrVec *v, const char *s); /* copies s */
void sv_push_owned(StrVec *v, char *s); /* takes ownership */
void sv_free(StrVec *v);
int sv_contains(const StrVec *v, const char *s);
void sv_sort(StrVec *v); /* lexicographic sort */
void sv_remove_at(StrVec *v, size_t i);

/* ------------------------------------------------------------------ */
/* String -> String map  (HashMap<String,String>)                     */
/* ------------------------------------------------------------------ */
typedef struct {
    char **keys;
    char **vals;
    size_t cap, count;
} StrMap;
void sm_init(StrMap *m);
void sm_put(StrMap *m, const char *k, const char *v); /* copies */
void sm_put_owned(StrMap *m, char *k, char *v);       /* takes ownership */
const char *sm_get(const StrMap *m, const char *k);   /* NULL if absent */
int sm_contains(const StrMap *m, const char *k);
size_t sm_size(const StrMap *m);
void sm_free(StrMap *m);
/* iterate: for (i=0;i<m->count;i++) if(m->keys[i]) { k=m->keys[i]; v=m->vals[i]; } */
void sm_keys(StrMap *m, StrVec *out); /* collect keys (owned copies) */

/* ------------------------------------------------------------------ */
/* String -> double map                                               */
/* ------------------------------------------------------------------ */
typedef struct {
    char **keys;
    double *vals;
    size_t cap, count;
} DblMap;
void dm_init(DblMap *m);
void dm_put(DblMap *m, const char *k, double v);
void dm_put_owned(DblMap *m, char *k, double v);
int dm_get(const DblMap *m, const char *k, double *out); /* 1 if found */
size_t dm_size(const DblMap *m);
void dm_free(DblMap *m);
void dm_keys(DblMap *m, StrVec *out);

/* ------------------------------------------------------------------ */
/* Graph: node -> adjacency list (unique neighbours)                   */
/* ------------------------------------------------------------------ */
typedef struct {
    char **keys;
    StrVec *adj;
    size_t cap, count;
} GraphMap;
void gm_init(GraphMap *g);
void gm_add_edge(GraphMap *g, const char *a, const char *b); /* dedups */
StrVec *gm_adj(GraphMap *g, const char *node);               /* NULL if absent */
void gm_free(GraphMap *g);
void gm_nodes(GraphMap *g, StrVec *out);

/* ------------------------------------------------------------------ */
/* Java-String-compatible helpers                                      */
/* ------------------------------------------------------------------ */
char *substring(const char *s, int begin, int end); /* end<0 => to end */
int index_of(const char *s, const char *needle, int from);
int last_index_of(const char *s, const char *needle, int from); /* from<0 => end */
int str_contains(const char *s, const char *needle);
int str_starts_with(const char *s, const char *p);
int str_ends_with(const char *s, const char *p);
char *trim_copy(const char *s); /* malloc'd */
void trim_inplace(char *s);
char *replace_char(const char *s, char from, char to); /* malloc'd */
char **split_tab(const char *s, int *out_n);           /* Java split("\t"), trailing empties kept */

/* number formatting (Java Double.toString style) */
void double_to_string(double x, char *out, size_t outsz);
double round2(double x); /* round to 2 decimals */

/* ------------------------------------------------------------------ */
/* Newick tree parsing + bipartition                                   */
/* ------------------------------------------------------------------ */
typedef struct {
    struct Phylo *phy;
    StrVec edges;       /* "A\tB" directed edge strings             */
    StrMap nsupports;   /* interior node name -> support string     */
    StrMap node_mark;   /* tip name -> mark string                  */
    DblMap node_branch; /* tip name -> branch length                */
    DblMap mark_branch; /* mark string -> branch length             */
    char *newick_tree;  /* internal working string                  */
    StrVec upper_lower; /* internal "node_k\ttip" edges             */
} NewickTree;

void newick_init(NewickTree *t);
/* Parse a newick line; fills edges/nsupports/node_mark/mark_branch.    */
void newick_parse(NewickTree *t, const char *line);
/* Generate bipartition strings "inode\tsupport\t[a, b]\t[c, d]".       */
/* Interior nodes visited in numeric order (divergence ④).              */
void newick_bipartitions(NewickTree *t, const char *query, StrVec *out);
void newick_free(NewickTree *t);

/* ------------------------------------------------------------------ */
/* Taxonomy + time (CalculateTime)                                     */
/* ------------------------------------------------------------------ */
typedef struct {
    StrMap merged;
    StrMap tax_id_parent;     /* taxid -> parent taxid      */
    StrMap id_time;           /* taxid -> time string       */
    StrMap id_name;           /* taxid -> scientific name   */
    StrMap name_id;           /* scientific_name -> taxid   */
    StrMap keynodes;          /* phylum/kingdom/superkingdom taxids (set) */
    StrMap abbreviation_name; /* abbrev -> full name         */
    StrMap name_abbreviation; /* full name -> abbrev         */
} Taxonomy;

void tax_init(Taxonomy *t);
void tax_free(Taxonomy *t);
void tax_load_nodes(Taxonomy *t, const char *path);
void tax_load_merged(Taxonomy *t, const char *path);
void tax_load_timeline(Taxonomy *t, const char *path);
void tax_load_names(Taxonomy *t, const char *path);
void tax_load_seqids(Taxonomy *t, const char *path);
void tax_find_ancestor(Taxonomy *t, const StrVec *group, StrVec *ancestor);
/* divergence ①: returns malloc'd (time, name) */
void tax_calculate_time(Taxonomy *t, const StrVec *group, char **time_out, char **name_out);

/* ------------------------------------------------------------------ */
/* HGT detection core (TestMonophyly/AllBipartitions/HGTInformation)   */
/* ------------------------------------------------------------------ */
typedef struct {
    int error;
    int single_tip;
    char *outcome; /* "query\tstrong\tweak\t(strong+weak)" or "" */
    StrVec direction_lines;
    char *rooted_tree, *root_alternatives;
    StrVec hgt_lines;       /* info lines for HGT_<workdir>.info.txt      */
    StrVec support_records; /* supportDonorsAndOptionals (for -igp)       */
} TreeResult;

void hgt_result_init(TreeResult *r);
void hgt_result_free(TreeResult *r);

struct RootOptionsTag;
/* Process one tree file for HGT detection. Fills `out`.                */
void hgt_process_tree(const char *tree_file, const char *query, Taxonomy *tax, const char *donor,
                      double cut, const char *optionals, const char *ignored, int min_strong_node,
                      int min_all_node, int min_outgroup_size, int min_receptor, int min_donor,
                      const char *blast_dir, const struct RootOptionsTag *root_options,
                      TreeResult *out);

#endif /* NESTEDIN13C_H */
