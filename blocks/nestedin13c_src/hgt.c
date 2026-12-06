/* hgt.c — HGT detection core: ABipartition + AllBipartitions +
 * TestMonophyly + HGTInformation + BLAST parsing, ported from the
 * decompiled Java (nestedIn13.jar), with the 4 approved divergences. */
#include "phylo.h"
#include <dirent.h>
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <sys/types.h>
#include <sys/stat.h>

#define SEP                                                                                        \
    "#########################################################################################"

static void warn_missing(const char *kind, const char *name) {
    fprintf(stderr, "[WARN] no %s for %s (treated as NA)\n", kind, name);
}

/* ---------------- read first line ---------------- */
static char *read_first_line(const char *path) {
    FILE *f = fopen(path, "r");
    if (!f)
        return NULL;
    StrBuf text;
    sb_init(&text);
    char buf[8192];
    size_t n;
    while ((n = fread(buf, 1, sizeof(buf), f))) {
        if (text.len + n > 8 * 1024 * 1024) {
            fclose(f);
            sb_free(&text);
            return NULL;
        }
        sb_append_n(&text, buf, n);
    }
    fclose(f);
    if (!text.len) {
        sb_free(&text);
        return NULL;
    }
    char *line = sb_detach(&text);
    size_t l = strlen(line);
    while (l && (line[l - 1] == '\n' || line[l - 1] == '\r'))
        line[--l] = '\0';
    return line;
}

/* ---------------- ABipartition ---------------- */
typedef struct {
    char *ingroup; /* "leaf1, leaf2, ..." or "" */
    char *outgroup;
    StrVec donor_seqs;
    StrVec optional_seqs;
    StrVec irrelevant;
    int outgroup_count;
    int nb_donor;
    StrVec all_leaves;
    int other_scenario;
} ABipart;

static void abip_free(ABipart *b) {
    free(b->ingroup);
    free(b->outgroup);
    sv_free(&b->donor_seqs);
    sv_free(&b->optional_seqs);
    sv_free(&b->irrelevant);
    sv_free(&b->all_leaves);
}

/* ---------------- Canonical Taxonomy Matching (dev19.11) ---------------- */
static int tax_has_ancestor_id(Taxonomy *tax, const char *leaf, const char *target_tid) {
    if (!tax || !leaf || !target_tid || !target_tid[0] || tax->tax_id_parent.cap == 0)
        return 0;
    StrVec ids;
    sv_init(&ids);
    if (!tax_path(tax, leaf, &ids)) {
        sv_free(&ids);
        return 0;
    }
    int hit = 0;
    for (size_t i = 0; i < ids.len; i++) {
        if (strcmp(ids.items[i], target_tid) == 0) {
            hit = 1;
            break;
        }
    }
    sv_free(&ids);
    return hit;
}

static int str_in_set(const char *s, const char *const *arr) {
    if (!s || !s[0])
        return 0;
    for (size_t i = 0; arr[i]; i++) {
        if (strcmp(s, arr[i]) == 0)
            return 1;
    }
    return 0;
}

static int any_tok_in_set(const StrVec *toks, const char *const *arr) {
    for (size_t i = 0; i < toks->len; i++) {
        if (str_in_set(toks->items[i], arr))
            return 1;
    }
    return 0;
}

static int leaf_matches_single_taxon(Taxonomy *tax, const char *leaf, const char *raw_key) {
    if (!leaf || !raw_key || !raw_key[0])
        return 0;

    static const char *const ARCHAEA_SET[] = {
        "Archaea", "Methanobacteriati", "Thermoproteati", "Promethearchaeati", "Nanobdellati", NULL
    };
    static const char *const BACTERIA_SET[] = {
        "Bacteria", "Bacillati", "Pseudomonadati", "Thermotogati", "Fusobacteriati", NULL
    };
    static const char *const VIRUS_SET[] = {
        "Viruses", "Abadenavirae", "Bamfordvirae", "Helvetiavirae", "Heunggongvirae",
        "Loebvirae", "Orthornavirae", "Pararnavirae", "Sangervirae", "Shotokuvirae",
        "Trapavirae", "Zilligvirae", "Monodnaviria", "Riboviria", "Varidnaviria",
        "Duplodnaviria", "Adnaviria", "Ribozyviria", NULL
    };
    static const char *const VIRIDIPLANTAE_PHYLA[] = {
        "Viridiplantae", "Streptophyta", "Chlorophyta", "Prasinodermophyta", "Tracheophyta", NULL
    };
    static const char *const GLAUCOPHYTA_SET[] = {
        "Glaucophyta", "Glaucocystophyceae", NULL
    };
    static const char *const ARCHAEPLASTIDA_SET[] = {
        "Archaeplastida", "Viridiplantae", "Rhodophyta", "Glaucophyta", "Glaucocystophyceae", NULL
    };
    static const char *const AMOEBOZOA_SET[] = {
        "Amoebozoa", "Discosea", "Evosea", "Tubulinea", "Archamoebae", "Mycetozoa", "Eumycetozoa", NULL
    };
    static const char *const EXCAVATA_SET[] = {
        "Excavata", "Discoba", "Metamonada", "Euglenozoa", "Fornicata",
        "Heterolobosea", "Parabasalia", "Preaxostyla", NULL
    };
    static const char *const SAR_SET[] = {
        "Chromalveolate", "Chromalveolat", "Stramenopiles", "Alveolata",
        "Cryptophyta", "Cryptophyceae", "Haptophyta", "Rhizaria", NULL
    };

    /* Extract taxonomy prefix before species/protein ID so species/gene substrings
     * (e.g. "NACA1" for -don NA) can NEVER trigger false keyword matches. */
    const char *at = strstr(leaf, "@@");
    size_t body_len = at ? (size_t)(at - leaf) : strlen(leaf);
    char *body = (char *)malloc(body_len + 1);
    memcpy(body, leaf, body_len);
    body[body_len] = '\0';

    char *d1 = strstr(body, "--");
    char *d2 = d1 ? strstr(d1 + 2, "--") : NULL;
    char *term1 = NULL;
    char *term2 = NULL;
    if (d1 && d2) {
        *d1 = '\0';
        *d2 = '\0';
        term1 = strdup(body);
        term2 = strdup(d1 + 2);
    } else if (d1) {
        *d1 = '\0';
        term1 = strdup(body);
        term2 = strdup("");
    } else {
        /* Bare synthetic test leaf without '--': take only prefix before '.' or '_' */
        size_t p = strcspn(body, "._");
        body[p] = '\0';
        term1 = strdup(body);
        term2 = strdup("");
    }
    free(body);

    StrVec t1_toks;
    sv_init(&t1_toks);
    if (term1[0]) {
        char *tcopy = strdup(term1);
        char *savep = NULL;
        for (char *tok = strtok_r(tcopy, ".", &savep); tok; tok = strtok_r(NULL, ".", &savep)) {
            if (tok[0])
                sv_push(&t1_toks, tok);
        }
        free(tcopy);
    }

    /* Canonicalize requested key */
    const char *k = raw_key;
    if (str_in_set(raw_key, ARCHAEA_SET))
        k = "Archaea";
    else if (str_in_set(raw_key, BACTERIA_SET))
        k = "Bacteria";
    else if (strcmp(raw_key, "Cryptophyceae") == 0)
        k = "Cryptophyta";
    else if (strcmp(raw_key, "Glaucocystophyceae") == 0)
        k = "Glaucophyta";

    int matched = 0;

    if (strcmp(k, "NA") == 0) {
        /* Match ONLY genuinely unclassified NA--NA (or NA--<empty>), NEVER NA--Discosea (Amoebozoa)
         * or NA--Euglenozoa (Excavata) or species/gene names containing "NA"! */
        if (strcmp(term1, "NA") == 0 && (term2[0] == '\0' || strcmp(term2, "NA") == 0))
            matched = 1;
    } else if (strcmp(k, "Archaea") == 0) {
        if (any_tok_in_set(&t1_toks, ARCHAEA_SET) || tax_has_ancestor_id(tax, leaf, "2157"))
            matched = 1;
    } else if (strcmp(k, "Bacteria") == 0) {
        if (any_tok_in_set(&t1_toks, BACTERIA_SET) || tax_has_ancestor_id(tax, leaf, "2"))
            matched = 1;
    } else if (strcmp(k, "Viruses") == 0) {
        if (any_tok_in_set(&t1_toks, VIRUS_SET) || tax_has_ancestor_id(tax, leaf, "10239")) {
            matched = 1;
        } else {
            for (size_t i = 0; i < t1_toks.len; i++) {
                if (str_ends_with(t1_toks.items[i], "virae") || str_ends_with(t1_toks.items[i], "viria")) {
                    matched = 1;
                    break;
                }
            }
        }
    } else if (strcmp(k, "Viridiplantae") == 0) {
        if (sv_contains(&t1_toks, "Viridiplantae") || str_in_set(term2, VIRIDIPLANTAE_PHYLA) ||
            tax_has_ancestor_id(tax, leaf, "33090"))
            matched = 1;
    } else if (strcmp(k, "Rhodophyta") == 0) {
        if (sv_contains(&t1_toks, "Rhodophyta") || strcmp(term2, "Rhodophyta") == 0 ||
            tax_has_ancestor_id(tax, leaf, "2763"))
            matched = 1;
    } else if (strcmp(k, "Glaucophyta") == 0) {
        if (any_tok_in_set(&t1_toks, GLAUCOPHYTA_SET) || str_in_set(term2, GLAUCOPHYTA_SET) ||
            tax_has_ancestor_id(tax, leaf, "38254") || tax_has_ancestor_id(tax, leaf, "3027285") ||
            tax_has_ancestor_id(tax, leaf, "2762"))
            matched = 1;
    } else if (strcmp(k, "Archaeplastida") == 0) {
        if (any_tok_in_set(&t1_toks, ARCHAEPLASTIDA_SET) || str_in_set(term2, VIRIDIPLANTAE_PHYLA) ||
            strcmp(term2, "Rhodophyta") == 0 || str_in_set(term2, GLAUCOPHYTA_SET) ||
            tax_has_ancestor_id(tax, leaf, "33090") || tax_has_ancestor_id(tax, leaf, "2763") ||
            tax_has_ancestor_id(tax, leaf, "38254") || tax_has_ancestor_id(tax, leaf, "3027285"))
            matched = 1;
    } else if (strcmp(k, "Metazoa") == 0) {
        if (sv_contains(&t1_toks, "Metazoa") || tax_has_ancestor_id(tax, leaf, "33208"))
            matched = 1;
    } else if (strcmp(k, "Fungi") == 0) {
        if (sv_contains(&t1_toks, "Fungi") || tax_has_ancestor_id(tax, leaf, "4751"))
            matched = 1;
    } else if (strcmp(k, "Amoebozoa") == 0) {
        if (any_tok_in_set(&t1_toks, AMOEBOZOA_SET) || str_in_set(term2, AMOEBOZOA_SET) ||
            tax_has_ancestor_id(tax, leaf, "554915"))
            matched = 1;
    } else if (strcmp(k, "Excavata") == 0) {
        if (any_tok_in_set(&t1_toks, EXCAVATA_SET) || str_in_set(term2, EXCAVATA_SET) ||
            tax_has_ancestor_id(tax, leaf, "2611352") || tax_has_ancestor_id(tax, leaf, "2611341"))
            matched = 1;
    } else if (strcmp(k, "Apusozoa") == 0) {
        if (sv_contains(&t1_toks, "Apusozoa") || strcmp(term2, "Apusozoa") == 0 ||
            tax_has_ancestor_id(tax, leaf, "172820"))
            matched = 1;
    } else if (strncmp(k, "Chromalveolat", 13) == 0) {
        if (any_tok_in_set(&t1_toks, SAR_SET) || str_in_set(term2, SAR_SET))
            matched = 1;
    } else if (strcmp(k, "Stramenopiles") == 0) {
        if (sv_contains(&t1_toks, "Stramenopiles") || strcmp(term2, "Stramenopiles") == 0 ||
            tax_has_ancestor_id(tax, leaf, "33634"))
            matched = 1;
    } else if (strcmp(k, "Alveolata") == 0) {
        if (sv_contains(&t1_toks, "Alveolata") || strcmp(term2, "Alveolata") == 0 ||
            tax_has_ancestor_id(tax, leaf, "33630"))
            matched = 1;
    } else if (strcmp(k, "Cryptophyta") == 0) {
        if (sv_contains(&t1_toks, "Cryptophyta") || sv_contains(&t1_toks, "Cryptophyceae") ||
            strcmp(term2, "Cryptophyta") == 0 || strcmp(term2, "Cryptophyceae") == 0 ||
            tax_has_ancestor_id(tax, leaf, "3027"))
            matched = 1;
    } else if (strcmp(k, "Haptophyta") == 0) {
        if (sv_contains(&t1_toks, "Haptophyta") || strcmp(term2, "Haptophyta") == 0 ||
            tax_has_ancestor_id(tax, leaf, "2830"))
            matched = 1;
    } else if (strcmp(k, "Rhizaria") == 0) {
        if (sv_contains(&t1_toks, "Rhizaria") || strcmp(term2, "Rhizaria") == 0 ||
            tax_has_ancestor_id(tax, leaf, "543769"))
            matched = 1;
    } else {
        /* Generic exact token match on term1 tokens or term2 (e.g. Choanoflagellata, Out, Heunggongvirae) */
        if (sv_contains(&t1_toks, k) || strcmp(term1, k) == 0 || strcmp(term2, k) == 0)
            matched = 1;
        else if (strcmp(k, "Choanoflagellata") == 0 && tax_has_ancestor_id(tax, leaf, "28009"))
            matched = 1;
        else if (strcmp(k, "Ichthyosporea") == 0 && tax_has_ancestor_id(tax, leaf, "127916"))
            matched = 1;
        else if (strcmp(k, "Filasterea") == 0 &&
                 (tax_has_ancestor_id(tax, leaf, "42461") || tax_has_ancestor_id(tax, leaf, "2687318")))
            matched = 1;
        else if (strcmp(k, "Rotosphaerida") == 0 && tax_has_ancestor_id(tax, leaf, "2686027"))
            matched = 1;
        else if (strcmp(k, "Aphelida") == 0 && tax_has_ancestor_id(tax, leaf, "1536429"))
            matched = 1;
    }

    sv_free(&t1_toks);
    free(term1);
    free(term2);
    return matched;
}

/* does `leaf` belong to any canonical taxon in comma-separated `keys`? */
static int contains_any_keyword(Taxonomy *tax, const char *leaf, const char *keys) {
    if (!keys || !keys[0])
        return 0;
    char *tmp = strdup(keys);
    char *save = NULL;
    int found = 0;
    for (char *k = strtok_r(tmp, ",", &save); k; k = strtok_r(NULL, ",", &save)) {
        while (*k == ' ')
            k++;
        if (leaf_matches_single_taxon(tax, leaf, k)) {
            found = 1;
            break;
        }
    }
    free(tmp);
    return found;
}

/* Java ABipartition.checkIngroup(query, donor, optionals, ignored)
 * CRITICAL FIX (dev19.11): evaluate `optionals` (self/recipient clade) BEFORE `donor`
 * (except for the historic within-Fungi `-don Fungi -opt Fungi` case) so recipient-clade
 * homologs (e.g. `Archaeplastida.Viridiplantae--` under `-opt Viridiplantae`, or
 * `Chromalveolate--Stramenopiles--` under `-opt Stramenopiles`, or `Archaea--` under
 * `-opt Methanobacteriati`) NEVER enter `b->donor_seqs` (`MSMH_OUT`)! */
static void abip_check_ingroup(ABipart *b, Phylo *tree, Taxonomy *tax, int edge_index,
                               const char *query, const char *donor, const char *optionals,
                               const char *ignored) {
    b->nb_donor = 0;
    b->outgroup_count = 0;
    StrVec leaves;
    sv_init(&leaves);
    int q = phy_find(tree, query);
    PEdge e = tree->edges[edge_index];
    int query_side = tree->hops[e.u * tree->n + q] < tree->hops[e.v * tree->n + q];
    for (int i = 0; i < tree->ntip; i++) {
        int v = tree->tips[i];
        const char *label = tree->nodes[v].label;
        sv_push(&b->all_leaves, label);
        int leaf_side = tree->hops[e.u * tree->n + v] < tree->hops[e.v * tree->n + v];
        if (leaf_side == query_side)
            sv_push(&leaves, label);
        else
            b->outgroup_count++;
    }
    int within_fungi_special = (donor && optionals &&
                                strcmp(donor, "Fungi") == 0 && strcmp(optionals, "Fungi") == 0);
    for (size_t i = 0; i < leaves.len; i++) {
        const char *l = leaves.items[i];
        if (strcmp(l, query) == 0)
            continue;
        if (!within_fungi_special && optionals && optionals[0]) {
            if (contains_any_keyword(tax, l, optionals)) {
                sv_push(&b->optional_seqs, l);
                continue;
            }
        }
        if (contains_any_keyword(tax, l, donor)) {
            b->nb_donor++;
            sv_push(&b->donor_seqs, l);
            continue;
        }
        if (within_fungi_special && optionals && optionals[0]) {
            if (contains_any_keyword(tax, l, optionals)) {
                sv_push(&b->optional_seqs, l);
                continue;
            }
        }
        if (ignored && ignored[0]) {
            if (contains_any_keyword(tax, l, ignored))
                continue;
        }
        sv_push(&b->irrelevant, l);
    }
    sv_free(&leaves);
}

/* Java ABipartition.getStatus() */
static int abip_get_status(const ABipart *b) {
    if (b->other_scenario != 0)
        return b->other_scenario;
    if (b->nb_donor >= 1) {
        if (b->irrelevant.len == 0)
            return 1;
        if (b->irrelevant.len < 3)
            return -1;
        return 0;
    }
    return -3;
}

/* Java ABipartition.getOutgroupStatus(cutoff) */
static int abip_get_outgroup_status(const ABipart *b, int cutoff) {
    return b->outgroup_count > 0 && b->outgroup_count >= cutoff ? 0 : -100;
}

/* ---------------- HGTInformation ---------------- */
typedef struct {
    Taxonomy *tax;
    DblMap sequence_score;
    DblMap sequence_evalue;
    DblMap sequence_BL;
    StrVec ingroup, outgroup, skip, all;
    StrVec ancestor_of_receptor;
    char *query;
} HgtInfo;

static void hgtinfo_init(HgtInfo *h, Taxonomy *tax) {
    h->tax = tax;
    dm_init(&h->sequence_score);
    dm_init(&h->sequence_evalue);
    dm_init(&h->sequence_BL);
    sv_init(&h->ingroup);
    sv_init(&h->outgroup);
    sv_init(&h->skip);
    sv_init(&h->all);
    sv_init(&h->ancestor_of_receptor);
    h->query = NULL;
}
static void hgtinfo_free(HgtInfo *h) {
    dm_free(&h->sequence_score);
    dm_free(&h->sequence_evalue);
    dm_free(&h->sequence_BL);
    sv_free(&h->ingroup);
    sv_free(&h->outgroup);
    sv_free(&h->skip);
    sv_free(&h->all);
    sv_free(&h->ancestor_of_receptor);
    free(h->query);
}

/* Java findScoreAndEValue(): parse BLAST files into score/evalue maps */
static void load_blast(const char *blast_dir, const char *qabbr, Taxonomy *tax, DblMap *score,
                       DblMap *evalue) {
    if (!blast_dir || !blast_dir[0] || !qabbr)
        return;
    DIR *d = opendir(blast_dir);
    if (!d)
        return;
    StrVec files;
    sv_init(&files);
    /* Round two searched one pooled database. Do not mix its E-values with
       legacy per-bucket searches when both checkpoints are present. */
    char merged[512];
    snprintf(merged, sizeof(merged), "%s_2refseq_merged", qabbr);
    struct stat st;
    if (fstatat(dirfd(d), merged, &st, 0) == 0 && S_ISREG(st.st_mode)) {
        sv_push(&files, merged);
    } else {
        struct dirent *de;
        while ((de = readdir(d))) {
            if (de->d_name[0] == '.')
                continue;
            char ex[512], hm[512], base[512];
            snprintf(ex, sizeof(ex), "%s_2refseq_ex", qabbr);
            snprintf(hm, sizeof(hm), "%s_2refseq_hmm", qabbr);
            snprintf(base, sizeof(base), "%s_2refseq", qabbr);
            if (str_ends_with(de->d_name, ex) || str_ends_with(de->d_name, hm) ||
                str_ends_with(de->d_name, base))
                sv_push(&files, de->d_name);
        }
    }
    closedir(d);
    sv_sort(&files);

    for (size_t fi = 0; fi < files.len; fi++) {
        char path[4096];
        snprintf(path, sizeof(path), "%s/%s", blast_dir, files.items[fi]);
        FILE *f = fopen(path, "r");
        if (!f)
            continue;
        char *line = NULL;
        size_t cap = 0;
        char seqabb[512] = "";
        int flag = 0;
        while (getline(&line, &cap, f) > 0) {
            size_t l = strlen(line);
            while (l && (line[l - 1] == '\n' || line[l - 1] == '\r'))
                line[--l] = '\0';
            if (str_starts_with(line, ">")) {
                int lastat = last_index_of(line, "@", -1);
                int sp = index_of(line, " ", lastat);
                char *ab = sp == -1 ? substring(line, 1, -1) : substring(line, 1, sp);
                char *t = trim_copy(ab);
                snprintf(seqabb, sizeof(seqabb), "%s", t);
                free(ab);
                free(t);
                flag = 1;
            }
            if (!str_contains(line, " Score = "))
                continue;
            /* score: between first '=' and first 'b' */
            int eq = index_of(line, "=", 0);
            int bpos = index_of(line, "b", 0);
            char *score_s = (eq >= 0 && bpos > eq) ? substring(line, eq + 1, bpos) : strdup("");
            char *score_t = trim_copy(score_s);
            free(score_s);
            double sc = atof(score_t);
            /* e-value: after '=' following first comma */
            int c1 = index_of(line, ",", 0);
            char *e;
            if (c1 >= 0) {
                int eq2 = index_of(line, "=", c1);
                int c2 = index_of(line, ",", c1 + 1);
                e = (eq2 >= 0)
                        ? (c2 > eq2 ? substring(line, eq2 + 1, c2) : substring(line, eq2 + 1, -1))
                        : strdup("");
            } else {
                e = strdup("");
            }
            char *et = trim_copy(e);
            free(e);
            double ev;
            if (str_contains(et, "e")) {
                /* split on 'e' */
                char *eptr = strchr(et, 'e');
                char *mant = substring(et, 0, (int)(eptr - et));
                char *exp = substring(et, (int)(eptr - et) + 1, -1);
                ev = atof(mant) * pow(10.0, atof(exp));
                free(mant);
                free(exp);
            } else {
                ev = atof(et);
            }
            if (flag) {
                const char *full = sm_get(&tax->abbreviation_name, seqabb);
                if (full) {
                    dm_put(score, full, sc);
                    dm_put(evalue, full, ev);
                } else {
                    warn_missing("seq-id mapping", seqabb);
                }
                flag = 0;
            }
            free(score_t);
            free(et);
        }
        free(line);
        fclose(f);
    }
    sv_free(&files);
}

/* divergence ③ helpers: min/max with missing -> NA (WARN, skip) */
static void find_min_evalue(DblMap *ev, const StrVec *group, char **name, double *val) {
    if (group->len == 0) {
        *name = strdup("NA");
        *val = 1.0;
        return;
    }
    double mn = INFINITY;
    const char *mname = NULL;
    for (size_t i = 0; i < group->len; i++) {
        double v;
        if (!dm_get(ev, group->items[i], &v)) {
            warn_missing("e-value", group->items[i]);
            continue;
        }
        if (v < mn) {
            mn = v;
            mname = group->items[i];
        }
    }
    if (!mname) {
        *name = strdup("NA");
        *val = 1.0;
        return;
    }
    *name = strdup(mname);
    *val = mn;
}
static void find_max_score(DblMap *sc, const StrVec *group, char **name, double *val) {
    if (group->len == 0) {
        *name = strdup("NA");
        *val = 0.0;
        return;
    }
    double mx = -INFINITY;
    const char *mname = NULL;
    for (size_t i = 0; i < group->len; i++) {
        double v;
        if (!dm_get(sc, group->items[i], &v)) {
            warn_missing("score", group->items[i]);
            continue;
        }
        if (v > mx) {
            mx = v;
            mname = group->items[i];
        }
    }
    if (!mname) {
        *name = strdup("NA");
        *val = 0.0;
        return;
    }
    *name = strdup(mname);
    *val = mx;
}
static void find_min_bl(DblMap *bl, const StrVec *group, char **name, double *val) {
    if (group->len == 0) {
        *name = strdup("NA");
        *val = NAN;
        return;
    }
    double mn = INFINITY;
    const char *mname = NULL;
    for (size_t i = 0; i < group->len; i++) {
        double v;
        if (!dm_get(bl, group->items[i], &v)) {
            warn_missing("branch length", group->items[i]);
            continue;
        }
        if (v < mn) {
            mn = v;
            mname = group->items[i];
        }
    }
    if (!mname) {
        *name = strdup("NA");
        *val = NAN;
        return;
    }
    *name = strdup(mname);
    *val = mn;
}

/* Directional CH: fraction of finite outgroup homologs strictly better than the
 * best ingroup value. flag selects the better direction:
 *   flag == 1 -> v < in_value (E-value / patristic distance, smaller is better)
 *   flag == 2 -> v > in_value (bitscore, larger is better)
 * Never flips to the worse fraction when the ingroup value is better. */
static double calc_ch(const StrVec *outgroup, double in_value, int flag, DblMap *data) {
    if (outgroup->len == 0)
        return 0.0;
    int count_better = 0, observed = 0;
    for (size_t i = 0; i < outgroup->len; i++) {
        double v;
        if (!dm_get(data, outgroup->items[i], &v) || !isfinite(v))
            continue;
        observed++;
        if (flag == 2) {
            if (v > in_value)
                count_better++;
        } else {
            if (v < in_value)
                count_better++;
        }
    }
    if (observed == 0)
        return 0.0;
    return (double)count_better / (double)observed;
}

/* Java HGTInformation.findIngroup() */
static void hgtinfo_find_ingroup(HgtInfo *h) {
    sv_free(&h->ingroup);
    sv_init(&h->ingroup);
    if (h->ancestor_of_receptor.len == 0)
        return;
    size_t acmp = h->ancestor_of_receptor.len - 1; /* compare size-1 */
    for (size_t i = 0; i < h->all.len; i++) {
        const char *name = h->all.items[i];
        /* lineage root-first */
        StrVec ids;
        sv_init(&ids);
        if (!tax_path(h->tax, name, &ids)) {
            sv_free(&ids);
            continue;
        }
        int flag = 1;
        for (size_t j = 0; j < acmp; j++) {
            /* ids root-first element j = ids[ids.len-1-j] */
            const char *idj = (j < ids.len) ? ids.items[ids.len - 1 - j] : "";
            if (strcmp(idj, h->ancestor_of_receptor.items[j]) == 0)
                continue;
            flag = 0;
            break;
        }
        for (size_t j = 0; j < h->skip.len; j++) {
            if (strcmp(h->skip.items[j], name) == 0) {
                flag = 0;
                break;
            }
        }
        if (strcmp(name, h->query) == 0)
            flag = 0;
        if (flag)
            sv_push(&h->ingroup, name);
        sv_free(&ids);
    }
}

/* Java HGTInformation.calculateHGTInformation() */
static char *hgtinfo_calculate(HgtInfo *h) {
    char *in_name;
    double in_ev;
    char *out_name;
    double out_ev;
    find_min_evalue(&h->sequence_evalue, &h->ingroup, &in_name, &in_ev);
    find_min_evalue(&h->sequence_evalue, &h->outgroup, &out_name, &out_ev);

    /* Default no-hit ingroup baseline (dev19.12.3): when no vertical ingroup
     * leaf exists on the tree after excluding skip (h->ingroup.len == 0),
     * apply E_in = 1.0, S_in = 0.0, hBL = 100.0 natively by default. */
    int empty_ingroup = (h->ingroup.len == 0);

    double AI, CHE;
    if (!strcmp(out_name, "NA") || !isfinite(out_ev)) {
        AI = NAN;
        CHE = NAN;
    } else if (empty_ingroup) {
        AI = round2(log10(1.0 + pow(10.0, -200.0)) - log10(out_ev + pow(10.0, -200.0)));
        CHE = round2(calc_ch(&h->outgroup, 1.0, 1, &h->sequence_evalue) * 100.0);
    } else if (!strcmp(in_name, "NA") || !isfinite(in_ev)) {
        AI = NAN;
        CHE = NAN;
    } else {
        AI = round2(log10(in_ev + pow(10.0, -200.0)) - log10(out_ev + pow(10.0, -200.0)));
        CHE = round2(calc_ch(&h->outgroup, in_ev, 1, &h->sequence_evalue) * 100.0);
    }

    char *in_sc_name;
    double in_sc;
    char *out_sc_name;
    double out_sc;
    find_max_score(&h->sequence_score, &h->ingroup, &in_sc_name, &in_sc);
    find_max_score(&h->sequence_score, &h->outgroup, &out_sc_name, &out_sc);

    double hU, CHS;
    if (!strcmp(out_sc_name, "NA") || !isfinite(out_sc)) {
        hU = NAN;
        CHS = NAN;
    } else if (empty_ingroup) {
        hU = round2(out_sc - 0.0);
        CHS = round2(calc_ch(&h->outgroup, 0.0, 2, &h->sequence_score) * 100.0);
    } else if (!strcmp(in_sc_name, "NA") || !isfinite(in_sc)) {
        hU = NAN;
        CHS = NAN;
    } else {
        hU = round2(out_sc - in_sc);
        CHS = round2(calc_ch(&h->outgroup, in_sc, 2, &h->sequence_score) * 100.0);
    }

    char *in_bl_name;
    double in_bl;
    char *out_bl_name;
    double out_bl;
    find_min_bl(&h->sequence_BL, &h->ingroup, &in_bl_name, &in_bl);
    find_min_bl(&h->sequence_BL, &h->outgroup, &out_bl_name, &out_bl);

    double hBL, CHBL;
    if (!strcmp(out_bl_name, "NA") || !isfinite(out_bl)) {
        hBL = NAN;
        CHBL = NAN;
    } else if (empty_ingroup) {
        hBL = 100.0;
        CHBL = 100.0;
    } else if (!strcmp(in_bl_name, "NA") || !isfinite(in_bl)) {
        hBL = NAN;
        CHBL = NAN;
    } else {
        hBL = round2(100.0 * (in_bl - out_bl) / (in_bl + out_bl + 1e-6));
        CHBL = round2(calc_ch(&h->outgroup, in_bl, 1, &h->sequence_BL) * 100.0);
    }

    /* representative: skip sequences sorted by min e-value, joined by ",".
     * Java iterates `count < skip.size()` with the ORIGINAL skip size (fixed),
     * NOT the shrinking skip1 size. */
    StrVec skip1;
    sv_init(&skip1);
    for (size_t i = 0; i < h->skip.len; i++)
        sv_push(&skip1, h->skip.items[i]);
    StrBuf rep;
    sb_init(&rep);
    int count;
    size_t nskip = h->skip.len;
    for (count = 1; count < (int)nskip; count++) {
        char *mn;
        double mv;
        find_min_evalue(&h->sequence_evalue, &skip1, &mn, &mv);
        (void)mv;
        sb_append(&rep, mn);
        sb_append_ch(&rep, ',');
        /* remove mn from skip1 */
        for (size_t i = 0; i < skip1.len; i++) {
            if (strcmp(skip1.items[i], mn) == 0) {
                sv_remove_at(&skip1, i);
                break;
            }
        }
        free(mn);
    }
    if (count == (int)nskip) {
        char *mn;
        double mv;
        find_min_evalue(&h->sequence_evalue, &skip1, &mn, &mv);
        (void)mv;
        sb_append(&rep, mn);
        free(mn);
    }
    sv_free(&skip1);

    char ai_s[64], che_s[64], hu_s[64], chs_s[64], hbl_s[64], chbl_s[64];
    if (isfinite(AI))
        double_to_string(AI, ai_s, sizeof(ai_s));
    else
        strcpy(ai_s, "NA");
    if (isfinite(CHE))
        double_to_string(CHE, che_s, sizeof(che_s));
    else
        strcpy(che_s, "NA");
    if (isfinite(hU))
        double_to_string(hU, hu_s, sizeof(hu_s));
    else
        strcpy(hu_s, "NA");
    if (isfinite(CHS))
        double_to_string(CHS, chs_s, sizeof(chs_s));
    else
        strcpy(chs_s, "NA");
    if (isfinite(hBL))
        double_to_string(hBL, hbl_s, sizeof(hbl_s));
    else
        strcpy(hbl_s, "NA");
    if (isfinite(CHBL))
        double_to_string(CHBL, chbl_s, sizeof(chbl_s));
    else
        strcpy(chbl_s, "NA");
    /* MsMsh = min-evalue name in outgroup (out_name) */
    StrBuf result;
    sb_init(&result);
    sb_append(&result, out_name);
    sb_append_ch(&result, '\t');
    sb_append(&result, rep.data);
    sb_append_ch(&result, '\t');
    sb_append(&result, ai_s);
    sb_append_ch(&result, '(');
    sb_append(&result, che_s);
    sb_append(&result, ")\t");
    sb_append(&result, hu_s);
    sb_append_ch(&result, '(');
    sb_append(&result, chs_s);
    sb_append(&result, ")\t");
    sb_append(&result, hbl_s);
    sb_append_ch(&result, '(');
    sb_append(&result, chbl_s);
    sb_append_ch(&result, ')');

    free(in_name);
    free(out_name);
    free(in_sc_name);
    free(out_sc_name);
    free(in_bl_name);
    free(out_bl_name);
    sb_free(&rep);
    return sb_detach(&result);
}

/* ================================================================== */
/* visitAllBipartitions (the core loop)                               */
/* ================================================================== */

typedef struct {
    char *record;
    int count;
    int strong;
    StrVec real_donor;
    StrVec real_receptor;
    char *direction;
    char *hgt_info_temp;
} SupportRec;

typedef struct {
    SupportRec *items;
    size_t len, cap;
} SupportRecVec;

static void srv_init(SupportRecVec *v) {
    v->items = NULL;
    v->len = v->cap = 0;
}
static void srv_free(SupportRecVec *v) {
    for (size_t i = 0; i < v->len; i++) {
        free(v->items[i].record);
        sv_free(&v->items[i].real_donor);
        sv_free(&v->items[i].real_receptor);
        free(v->items[i].hgt_info_temp);
        free(v->items[i].direction);
    }
    free(v->items);
    v->items = NULL;
    v->len = v->cap = 0;
}
static void srv_insert(SupportRecVec *v, size_t idx, const SupportRec *r) {
    if (v->len == v->cap) {
        size_t nc = v->cap ? v->cap * 2 : 16;
        v->items = realloc(v->items, nc * sizeof(SupportRec));
        v->cap = nc;
    }
    memmove(&v->items[idx + 1], &v->items[idx], (v->len - idx) * sizeof(SupportRec));
    v->items[idx] = *r;
    v->len++;
}
static void srv_push(SupportRecVec *v, const SupportRec *r) {
    if (v->len == v->cap) {
        size_t nc = v->cap ? v->cap * 2 : 16;
        v->items = realloc(v->items, nc * sizeof(SupportRec));
        v->cap = nc;
    }
    v->items[v->len++] = *r;
}

/* de-dup key: sorted donor seqs joined by "," */
static char *donor_key(StrVec *donors) {
    StrVec s;
    sv_init(&s);
    for (size_t i = 0; i < donors->len; i++)
        sv_push(&s, donors->items[i]);
    sv_sort(&s);
    StrBuf b;
    sb_init(&b);
    for (size_t i = 0; i < s.len; i++) {
        if (i)
            sb_append_ch(&b, ',');
        sb_append(&b, s.items[i]);
    }
    sv_free(&s);
    return sb_detach(&b);
}

static int vec_contains(const StrVec *v, const char *s) {
    return sv_contains(v, s);
}

void hgt_result_init(TreeResult *r) {
    r->error = 0;
    r->single_tip = 0;
    r->outcome = NULL;
    r->rooted_tree = NULL;
    r->root_alternatives = NULL;
    sv_init(&r->direction_lines);
    sv_init(&r->hgt_lines);
    sv_init(&r->support_records);
}
void hgt_result_free(TreeResult *r) {
    free(r->outcome);
    free(r->rooted_tree);
    free(r->root_alternatives);
    sv_free(&r->direction_lines);
    sv_free(&r->hgt_lines);
    sv_free(&r->support_records);
}

void hgt_process_tree(const char *tree_file, const char *query, Taxonomy *tax, const char *donor,
                      double cut, const char *optionals, const char *ignored, int min_strong_node,
                      int min_all_node, int min_outgroup_size, int min_receptor, int min_donor,
                      const char *blast_dir, const RootOptions *root_options, TreeResult *out) {
    if (cut > 0 && cut <= 1)
        cut *= 100;
    char *line = read_first_line(tree_file);
    if (!line) {
        out->error = 1;
        return;
    }

    NewickTree nt;
    newick_init(&nt);
    char parse_error[128];
    nt.phy = phy_parse_nesting_input(line, parse_error, sizeof(parse_error));
    if (!nt.phy)
        fprintf(stderr, "[ERROR] tree: %s\n", parse_error);
    free(line);
    if (nt.phy) {
        for (int i = 0; i < nt.phy->ntip; i++) {
            int v = nt.phy->tips[i];
            const char *full = sm_get(&tax->abbreviation_name, nt.phy->nodes[v].label);
            if (full) {
                free(nt.phy->nodes[v].label);
                nt.phy->nodes[v].label = strdup(full);
            }
        }
    }
    if (nt.phy && nt.phy->ntip == 1 && !strcmp(nt.phy->nodes[nt.phy->tips[0]].label, query)) {
        out->single_tip = 1;
        newick_free(&nt);
        return;
    }
    if (!nt.phy || nt.phy->ntip == 1 || phy_find(nt.phy, query) < 0) {
        fprintf(stderr, "[ERROR] tree/query unavailable: %s\n", query);
        newick_free(&nt);
        out->error = 1;
        return;
    }
    phy_root(nt.phy, root_options); /* 1. Root before nested candidate discovery. */
    if (!strncmp(nt.phy->status, "mad_", 4) || !strcmp(nt.phy->status, "outgroup"))
        out->rooted_tree = phy_newick(nt.phy, nt.phy->best);

    StrBuf alt;
    sb_init(&alt);
    for (int k = 0; k < nt.phy->nr; k++) {
        char *nw = phy_newick(nt.phy, k);
        sb_append(&alt, nw);
        sb_append_ch(&alt, '\n');
        free(nw);
    }
    out->root_alternatives = sb_detach(&alt);
    StrVec bipartitions;
    sv_init(&bipartitions);
    newick_bipartitions(&nt, query, &bipartitions);

    HgtInfo hg;
    hgtinfo_init(&hg, tax);
    hg.query = strdup(query);

    /* AllBipartitions state */
    StrVec Donors;
    sv_init(&Donors);
    StrVec DonorsStrong;
    sv_init(&DonorsStrong);
    StrVec allLeaves;
    sv_init(&allLeaves);
    SupportRecVec support;
    srv_init(&support);

    for (size_t bi = 0; bi < bipartitions.len; bi++) {
        const char *bpstr = bipartitions.items[bi];
        /* data = split('\t') -> [inode, support, "[a, b]", "[c, d]"] */
        int dn = 0;
        char **data = split_tab(bpstr, &dn);
        if (dn < 4) {
            for (int i = 0; i < dn; i++)
                free(data[i]);
            free(data);
            continue;
        }

        int flag1 = 1, flag2 = 1;
        if (strcmp(data[1], "-1") == 0) {
            flag1 = 0;
            flag2 = 0;
        } else {
            char *sp = strdup(data[1]);
            char *save = NULL;
            for (char *tok = strtok_r(sp, "/", &save); tok; tok = strtok_r(NULL, "/", &save)) {
                double s = atof(tok);
                if (s > 1.0) {
                    if (s < cut)
                        flag1 = 0;
                } else {
                    if (s < cut / 100.0)
                        flag1 = 0;
                }
                if (s <= 0.0)
                    flag2 = 0;
            }
            free(sp);
        }

        char *half01 = substring(data[2], 1, (int)strlen(data[2]) - 1);
        char *half02 = substring(data[3], 1, (int)strlen(data[3]) - 1);
        ABipart bp;
        memset(&bp, 0, sizeof(bp));
        sv_init(&bp.donor_seqs);
        sv_init(&bp.optional_seqs);
        sv_init(&bp.irrelevant);
        sv_init(&bp.all_leaves);
        bp.other_scenario = 0;
        abip_check_ingroup(&bp, nt.phy, tax, atoi(data[0] + 5), query, donor, optionals, ignored);
        if (allLeaves.len == 0) {
            for (size_t i = 0; i < bp.all_leaves.len; i++)
                sv_push(&allLeaves, bp.all_leaves.items[i]);
        }

        int baseStatus = abip_get_status(&bp);
        int ogStatus = abip_get_outgroup_status(&bp, min_outgroup_size);
        int aStatus = baseStatus + ogStatus;
        /* Mathematically principled donor-subclade relaxation (dev19.12.1 wet-lab):
         * when a nested donor clade carries >= min_receptor recipient leaves and
         * >= min_donor donor leaves, the presence of extra non-recipient/non-donor
         * leaves on the query side (status 0, i.e. >= 3 irrelevant leaves) is not
         * evidence against a donor subclade; it only means the tree is not strictly
         * binary-clean. Accept that bipartition iff its support already passed
         * flag1 so candidate discovery is driven by topology + support, while
         * downstream direction/context/metric filters retain specificity. */
        int relaxed_nested_donor = (baseStatus == 0 && flag1 && bp.nb_donor >= min_donor &&
                                    (int)(bp.optional_seqs.len + 1) >= min_receptor);
        if (aStatus > 0 || relaxed_nested_donor) {
            char *name1 = NULL, *time1 = NULL, *name2 = NULL, *time2 = NULL;

            StrVec realDonor;
            sv_init(&realDonor);
            StrVec realReceptor;
            sv_init(&realReceptor);
            char *hgt_temp = NULL;

            if (flag1) {
                char *dk = donor_key(&bp.donor_seqs);
                if (!vec_contains(&Donors, dk))
                    sv_push(&Donors, dk);
                char *dk2 = donor_key(&bp.donor_seqs);
                if (vec_contains(&DonorsStrong, dk2)) {
                    free(dk);
                    free(dk2);
                    abip_free(&bp);
                    free(half01);
                    free(half02);
                    for (int i = 0; i < dn; i++)
                        free(data[i]);
                    free(data);
                    sv_free(&realDonor);
                    sv_free(&realReceptor);
                    continue;
                }
                sv_push(&DonorsStrong, dk2);
                if (getenv("NCDEBUG"))
                    fprintf(stderr, "[STRONG] %s support=%s donors=[%s]\n", data[0], data[1], dk2);
                free(dk);
                free(dk2);
            } else {
                if (!flag2) {
                    abip_free(&bp);
                    free(half01);
                    free(half02);
                    for (int i = 0; i < dn; i++)
                        free(data[i]);
                    free(data);
                    sv_free(&realDonor);
                    sv_free(&realReceptor);
                    continue;
                }
                char *dk = donor_key(&bp.donor_seqs);
                if (vec_contains(&Donors, dk)) {
                    free(dk);
                    abip_free(&bp);
                    free(half01);
                    free(half02);
                    for (int i = 0; i < dn; i++)
                        free(data[i]);
                    free(data);
                    sv_free(&realDonor);
                    sv_free(&realReceptor);
                    continue;
                }
                sv_push(&Donors, dk);
            }

            int count = (int)bp.donor_seqs.len + (int)bp.optional_seqs.len;

            /* 3. Assess direction using rooted topology and taxonomic LCAs.
               Timeline values do not participate. Keep query-relative metric groups. */
            char *direction = NULL;
            int role = phy_direction(nt.phy, tax, query, &bp.donor_seqs, &bp.optional_seqs,
                                     cut > 0 ? (cut <= 1 ? 100 * cut : cut) : 70, &direction);
            StrVec recq;
            sv_init(&recq);
            sv_push(&recq, query);
            for (size_t k = 0; k < bp.optional_seqs.len; k++)
                sv_push(&recq, bp.optional_seqs.items[k]);
            tax_calculate_time(tax, &bp.donor_seqs, &time1, &name1);
            tax_calculate_time(tax, &recq, &time2, &name2);
            sv_free(&recq);
            int np = (int)bp.donor_seqs.len, nq = (int)bp.optional_seqs.len + 1;
            int incoming = np >= min_donor && nq >= min_receptor;
            int outgoing = nq >= min_donor && np >= min_receptor;
            if ((role == 1 && !incoming) || (role == 2 && !outgoing) ||
                (!role && !incoming && !outgoing)) {
                free(name1);
                free(time1);
                free(name2);
                free(time2);
                free(direction);
                abip_free(&bp);
                free(half01);
                free(half02);
                for (int k = 0; k < dn; k++)
                    free(data[k]);
                free(data);
                sv_free(&realDonor);
                sv_free(&realReceptor);
                continue;
            }
            StrBuf ht;
            sb_init(&ht);
            sb_append(&ht, query);
            sb_append_ch(&ht, '\t');
            sb_append(&ht, role == 1 ? "asReceptor" : role == 2 ? "asDonor" : "unresolved");
            sb_append_ch(&ht, '\t');
            sb_append(&ht, role == 1 ? name1 : role == 2 ? name2 : "NA");
            sb_append_ch(&ht, '\t');
            sb_append(&ht, role == 1 ? time1 : role == 2 ? time2 : "NA");
            sb_append_ch(&ht, '\t');
            sb_append(&ht, role == 1 ? name2 : role == 2 ? name1 : "NA");
            sb_append_ch(&ht, '\t');
            sb_append(&ht, role == 1 ? time2 : role == 2 ? time1 : "NA");
            hgt_temp = sb_detach(&ht);
            for (size_t k = 0; k < bp.donor_seqs.len; k++)
                sv_push(&realDonor, bp.donor_seqs.items[k]);
            for (size_t k = 0; k < bp.optional_seqs.len; k++)
                sv_push(&realReceptor, bp.optional_seqs.items[k]);

            /* build record */
            StrVec doq;
            sv_init(&doq);
            for (size_t i = 0; i < bp.donor_seqs.len; i++)
                sv_push(&doq, bp.donor_seqs.items[i]);
            if (doq.len > 0) {
                for (size_t i = 0; i < bp.optional_seqs.len; i++)
                    sv_push(&doq, bp.optional_seqs.items[i]);
            }
            if (doq.len > 0)
                sv_push(&doq, query);

            StrBuf record;
            sb_init(&record);
            sb_append(&record, SEP);
            sb_append(&record, "\ningroup\t");
            sb_append(&record, data[1]);
            sb_append_ch(&record, '\t');
            for (size_t i = 0; i < bp.donor_seqs.len; i++) {
                if (i)
                    sb_append_ch(&record, ',');
                sb_append(&record, bp.donor_seqs.items[i]);
            }
            sb_append_ch(&record, '\t');
            for (size_t i = 0; i < bp.optional_seqs.len; i++) {
                if (i)
                    sb_append_ch(&record, ',');
                sb_append(&record, bp.optional_seqs.items[i]);
            }
            if (name1) {
                sb_append(&record, "\n#//time\tdonor\tdonortime\treceptor\treceptortime");
                sb_append(&record, "\ntime\t");
                sb_append(&record, name1);
                sb_append_ch(&record, '\t');
                sb_append(&record, time1);
                sb_append_ch(&record, '\t');
                sb_append(&record, name2);
                sb_append_ch(&record, '\t');
                sb_append(&record, time2);
            }
            for (size_t i = 0; i < doq.len; i++) {
                /* Java: nodeBL = calculateNodeBL(seq), ancestorNode = data[0] */
                int ei = atoi(data[0] + 5), qv = phy_find(nt.phy, query),
                    lv = phy_find(nt.phy, doq.items[i]);
                PEdge edge = nt.phy->edges[ei];
                int boundary =
                    nt.phy->hops[edge.u * nt.phy->n + qv] < nt.phy->hops[edge.v * nt.phy->n + qv]
                        ? edge.u
                        : edge.v;
                double bl2 =
                    nt.phy->lengths_ok && lv >= 0 ? nt.phy->dist[lv * nt.phy->n + boundary] : NAN;
                sb_append(&record, "\nnodeBL\t");
                sb_append(&record, doq.items[i]);
                char bs[64];
                double_to_string(bl2, bs, sizeof(bs));
                sb_append_ch(&record, '\t');
                sb_append(&record, bs);
            }
            sb_append_ch(&record, '\n');

            SupportRec rec;
            rec.record = sb_detach(&record);
            rec.count = count;
            rec.strong = flag1;
            rec.real_donor = realDonor;
            rec.real_receptor = realReceptor;
            rec.hgt_info_temp = hgt_temp;
            rec.direction = direction;

            if (support.len == 0) {
                srv_push(&support, &rec);
            } else {
                int inserted = 0;
                for (size_t i = 0; i < support.len; i++) {
                    if (support.items[i].count >= count)
                        continue;
                    srv_insert(&support, i, &rec);
                    inserted = 1;
                    break;
                }
                if (!inserted)
                    srv_push(&support, &rec);
            }

            free(name1);
            free(time1);
            free(name2);
            free(time2);
            sv_free(&doq);
        } else if (aStatus != -1 || bp.irrelevant.len == 0) {
            /* minor contamination branch: only track when aStatus==-1 and non-empty;
               Java tracks into minorContaminations lists which are not used downstream */
        }

        abip_free(&bp);
        free(half01);
        free(half02);
        for (int i = 0; i < dn; i++)
            free(data[i]);
        free(data);
    }

    /* after loop: build allLeaves BL map + info lines */
    if (support.len > 0) {
        /* 4. Load BLAST once, then compute query-relative metrics. */
        if (blast_dir && blast_dir[0]) {
            const char *qabbr = sm_get(&tax->name_abbreviation, query);
            if (qabbr)
                load_blast(blast_dir, qabbr, tax, &hg.sequence_score, &hg.sequence_evalue);
        }

        /* sequence_BL map for all leaves */
        DblMap seq_bl;
        dm_init(&seq_bl);
        for (size_t i = 0; i < allLeaves.len; i++) {
            double bl = phy_distance(nt.phy, allLeaves.items[i], query);
            dm_put(&seq_bl, allLeaves.items[i], bl);
        }
        hg.sequence_BL = seq_bl;
        hg.all = allLeaves;

        for (size_t i = 0; i < support.len; i++) {
            hg.outgroup = support.items[i].real_donor;
            hg.skip = support.items[i].real_receptor;
            /* divergence ②: ancestor of receptor includes query */
            StrVec recq;
            sv_init(&recq);
            for (size_t k = 0; k < support.items[i].real_receptor.len; k++)
                sv_push(&recq, support.items[i].real_receptor.items[k]);
            sv_push(&recq, query);
            sv_free(&hg.ancestor_of_receptor);
            sv_init(&hg.ancestor_of_receptor);
            tax_find_ancestor(tax, &recq, &hg.ancestor_of_receptor);
            sv_free(&recq);

            hgtinfo_find_ingroup(&hg);
            char *metrics = hgtinfo_calculate(&hg);
            StrBuf line;
            sb_init(&line);
            sb_append(&line, support.items[i].hgt_info_temp);
            sb_append_ch(&line, '\t');
            sb_append(&line, metrics);
            sb_append_ch(&line, '\t');
            char lvl[32];
            snprintf(lvl, sizeof(lvl), "%d", (int)(i + 1));
            sb_append(&line, lvl);
            sv_push_owned(&out->hgt_lines, sb_detach(&line));
            StrBuf audit;
            sb_init(&audit);
            sb_append(&audit, out->hgt_lines.items[out->hgt_lines.len - 1]);
            sb_append_ch(&audit, '\t');
            sb_append(&audit, support.items[i].direction);
            sv_push_owned(&out->direction_lines, sb_detach(&audit));
            free(metrics);
        }
    }

    /* fate */
    /* remove DonorsStrong from Donors */
    for (size_t i = 0; i < DonorsStrong.len; i++) {
        for (size_t j = 0; j < Donors.len; j++) {
            if (strcmp(DonorsStrong.items[i], Donors.items[j]) == 0) {
                sv_remove_at(&Donors, j);
                break;
            }
        }
    }
    int strong = 0;
    for (size_t i = 0; i < support.len; i++)
        strong += support.items[i].strong;
    int weak = (int)support.len - strong;

    /* Java Task.fate(strong, weak, fixed=0) */
    int fate;
    if (strong > min_strong_node)
        fate = 9;
    else if (strong == min_strong_node && (strong + weak) >= min_all_node)
        fate = 2;
    else if (strong == 1)
        fate = 1;
    else
        fate = 0;

    if (fate > 1) {
        StrBuf oc;
        sb_init(&oc);
        sb_append(&oc, query);
        sb_append_ch(&oc, '\t');
        char s1[32], s2[32], s3[32];
        snprintf(s1, sizeof(s1), "%d", strong);
        snprintf(s2, sizeof(s2), "%d", weak);
        snprintf(s3, sizeof(s3), "%d", strong + weak);
        sb_append(&oc, s1);
        sb_append_ch(&oc, '\t');
        sb_append(&oc, s2);
        sb_append_ch(&oc, '\t');
        sb_append(&oc, s3);
        out->outcome = sb_detach(&oc);

        /* support records (for -igp .ingroup.txt) */
        for (size_t i = 0; i < support.len; i++) {
            sv_push(&out->support_records, support.items[i].record);
        }
    }

    if (fate <= 1) {
        sv_free(&out->hgt_lines);
        sv_init(&out->hgt_lines);
        sv_free(&out->direction_lines);
        sv_init(&out->direction_lines);
    }
    srv_free(&support);
    sv_free(&Donors);
    sv_free(&DonorsStrong);
    sv_free(&allLeaves);
    sv_free(&bipartitions);
    /* hg.outgroup/skip/all shallow-copy support.items[].real_donor/real_receptor
       and the allLeaves item pointers, already released above by srv_free/sv_free.
       Reset them to prevent hgtinfo_free from freeing the same memory twice. */
    sv_init(&hg.outgroup);
    sv_init(&hg.skip);
    sv_init(&hg.all);
    hgtinfo_free(&hg);
    newick_free(&nt);
}
