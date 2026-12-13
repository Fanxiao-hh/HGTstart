/* taxonomy.c — taxonomy DB loading (nodes/names/merged/TimeLine/seq-id) and
 * CalculateTime (findAncestor + calculate_time with divergence ① parent+child
 * average fallback). */
#include "phylo.h"
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

/* ---------------- Taxonomy ---------------- */
void tax_init(Taxonomy *t) {
    sm_init(&t->tax_id_parent);
    sm_init(&t->merged);
    sm_init(&t->id_time);
    sm_init(&t->id_name);
    sm_init(&t->name_id);
    sm_init(&t->keynodes);
    sm_init(&t->abbreviation_name);
    sm_init(&t->name_abbreviation);
}
void tax_free(Taxonomy *t) {
    sm_free(&t->tax_id_parent);
    sm_free(&t->merged);
    sm_free(&t->id_time);
    sm_free(&t->id_name);
    sm_free(&t->name_id);
    sm_free(&t->keynodes);
    sm_free(&t->abbreviation_name);
    sm_free(&t->name_abbreviation);
}

/* Read nodes.dmp: split("\t"); id[0]=taxid, id[2]=parent, id[4]=rank. */
void tax_load_nodes(Taxonomy *t, const char *path) {
    FILE *f = fopen(path, "r");
    if (!f)
        return;
    char *line = NULL;
    size_t cap = 0;
    while (getline(&line, &cap, f) > 0) {
        int n = 0;
        char **id = split_tab(line, &n);
        if (n >= 5) {
            sm_put_owned(&t->tax_id_parent, trim_copy(id[0]), trim_copy(id[2]));
            char *rank = trim_copy(id[4]);
            if (strcmp(rank, "phylum") == 0 || strcmp(rank, "kingdom") == 0 ||
                strcmp(rank, "superkingdom") == 0) {
                char *kid = trim_copy(id[0]);
                sm_put(&t->keynodes, kid, rank);
                free(kid);
            }
            free(rank);
        }
        for (int i = 0; i < n; i++)
            free(id[i]);
        free(id);
    }
    free(line);
    fclose(f);
}

/* Read merged.dmp: split("\t"); id[0]=old taxid, id[2]=new taxid. */
void tax_load_merged(Taxonomy *t, const char *path) {
    FILE *f = fopen(path, "r");
    if (!f)
        return;
    char *line = NULL;
    size_t cap = 0;
    while (getline(&line, &cap, f) > 0) {
        int n = 0;
        char **id = split_tab(line, &n);
        if (n >= 3) {
            sm_put_owned(&t->merged, trim_copy(id[0]), trim_copy(id[2]));
        }
        for (int i = 0; i < n; i++)
            free(id[i]);
        free(id);
    }
    free(line);
    fclose(f);
}

/* Read TimeLine.txt: split("\t"); [2]=taxid, [3]=time. */
void tax_load_timeline(Taxonomy *t, const char *path) {
    FILE *f = fopen(path, "r");
    if (!f)
        return;
    char *line = NULL;
    size_t cap = 0;
    while (getline(&line, &cap, f) > 0) {
        int n = 0;
        char **id = split_tab(line, &n);
        if (n >= 4) {
            sm_put_owned(&t->id_time, trim_copy(id[2]), trim_copy(id[3]));
        }
        for (int i = 0; i < n; i++)
            free(id[i]);
        free(id);
    }
    free(line);
    fclose(f);
}

/* Read names.dmp: split("\t"); [0]=taxid, [2]=name, [6]=name class. */
void tax_load_names(Taxonomy *t, const char *path) {
    FILE *f = fopen(path, "r");
    if (!f)
        return;
    char *line = NULL;
    size_t cap = 0;
    while (getline(&line, &cap, f) > 0) {
        int n = 0;
        char **id = split_tab(line, &n);
        if (n >= 7) {
            if (str_contains(id[6], "scientific name")) {
                char *tid_c = trim_copy(id[0]);
                char *nm_c = trim_copy(id[2]);
                char *nm_u = replace_char(nm_c, ' ', '_');
                if (!sm_contains(&t->name_id, nm_u))
                    sm_put(&t->name_id, nm_u, tid_c);
                free(nm_u);
                sm_put_owned(&t->id_name, tid_c, nm_c);
            }
        }
        for (int i = 0; i < n; i++)
            free(id[i]);
        free(id);
    }
    free(line);
    fclose(f);
}

/* Read Database/Query_sequences_id.txt: split("\t"); [0]=abbrev, [1]=full name. */
void tax_load_seqids(Taxonomy *t, const char *path) {
    FILE *f = fopen(path, "r");
    if (!f)
        return;
    char *line = NULL;
    size_t cap = 0;
    while (getline(&line, &cap, f) > 0) {
        int n = 0;
        char **id = split_tab(line, &n);
        if (n >= 2) {
            char *ab = trim_copy(id[0]);
            char *nm = trim_copy(id[1]);
            sm_put(&t->abbreviation_name, ab, nm);
            sm_put(&t->name_abbreviation, nm, ab);
            free(ab);
            free(nm);
        }
        for (int i = 0; i < n; i++)
            free(id[i]);
        free(id);
    }
    free(line);
    fclose(f);
}

/* taxid from a sequence name: text after last '@' (Java CalculateTime). */
void tax_find_ancestor(Taxonomy *t, const StrVec *group, StrVec *ancestor) {
    for (size_t i = 0; i < group->len; i++) {
        StrVec ids;
        sv_init(&ids);
        if (!tax_path(t, group->items[i], &ids)) {
            sv_free(&ids);
            sv_free(ancestor);
            sv_init(ancestor);
            return;
        }
        if (i == 0) {
            for (size_t k = ids.len; k > 0; k--)
                sv_push(ancestor, ids.items[k - 1]);
        } else {
            size_t k = 0;
            while (k < ancestor->len && k < ids.len &&
                   !strcmp(ancestor->items[k], ids.items[ids.len - 1 - k]))
                k++;
            while (ancestor->len > k)
                sv_remove_at(ancestor, ancestor->len - 1);
        }
        sv_free(&ids);
    }
}

/* _time(tid): return id_time[tid] if present and != "NA", else NULL. */
static const char *time_of(const Taxonomy *t, const char *tid) {
    const char *v = sm_get(&t->id_time, tid);
    if (!v)
        return NULL;
    if (strcmp(v, "NA") == 0)
        return NULL;
    char *end;
    double age = strtod(v, &end);
    if (end == v || *end || !isfinite(age) || age < 0)
        return NULL;
    return v;
}

/* Java-style name for a time node: id_name[tid] with spaces->'_', else "-". */
static void node_name(const Taxonomy *t, const char *tid, StrBuf *out) {
    const char *nm = sm_get(&t->id_name, tid);
    if (nm) {
        char *r = replace_char(nm, ' ', '_');
        sb_append(out, r);
        free(r);
    } else {
        sb_append(out, "-");
    }
}

/* Exact LCA age annotation only. Missing ages remain NA; no imputation. */
void tax_calculate_time(Taxonomy *t, const StrVec *group, char **time_out, char **name_out) {
    if (group->len == 0) {
        *time_out = strdup("NA");
        *name_out = strdup("-");
        return;
    }
    StrVec ancestor;
    sv_init(&ancestor);
    tax_find_ancestor(t, group, &ancestor);
    if (ancestor.len == 0) {
        *time_out = strdup("NA");
        *name_out = strdup("-");
        sv_free(&ancestor);
        return;
    }
    const char *lca = ancestor.items[ancestor.len - 1];

    StrBuf time;
    sb_init(&time);
    StrBuf name;
    sb_init(&name);
    node_name(t, lca, &name);

    const char *t_lca = time_of(t, lca);
    if (t_lca) {
        sb_append(&time, t_lca); /* raw string */
    } else {
        sb_append(&time, "NA"); /* Taxonomic ages are annotations, never imputed. */
    }

    /* keynode prefix: prepend id_name for each keynode ancestor (leaf->root) */
    StrVec prefixes;
    sv_init(&prefixes);
    for (size_t i = ancestor.len; i > 0; i--) {
        const char *tid = ancestor.items[i - 1];
        if (sm_contains(&t->keynodes, tid)) {
            const char *nm = sm_get(&t->id_name, tid);
            if (nm) {
                char *r = replace_char(nm, ' ', '_');
                sv_push(&prefixes, r);
                free(r);
            }
        }
    }
    /* prefixes are leaf->root order; reverse to root->leaf and join with "." */
    StrBuf fullname;
    sb_init(&fullname);
    for (size_t i = prefixes.len; i > 0; i--) {
        sb_append(&fullname, prefixes.items[i - 1]);
        sb_append_ch(&fullname, '.');
    }
    sb_append(&fullname, name.data);

    *time_out = sb_detach(&time);
    *name_out = sb_detach(&fullname);
    sv_free(&prefixes);
    sb_free(&name);
    sv_free(&ancestor);
}
