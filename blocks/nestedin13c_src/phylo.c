/* Native rooting and local direction assessment. MAD objective implemented from
 * Tria et al. (2017), doi:10.1038/s41559-017-0193; no external program required.
 * Direction is a conditional topology heuristic, not DTL or a probability. */
#include "phylo.h"
#include <ctype.h>
#include <float.h>
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

typedef struct {
    const char *s;
    size_t i;
    Phylo *t;
    int failed, depth, allow_single_tip_root;
} Parser;
static int node(Phylo *t) {
    t->nodes = realloc(t->nodes, (t->n + 1) * sizeof(PNode));
    t->nodes[t->n] = (PNode){NULL, 0};
    return t->n++;
}
static void edge(Phylo *t, int u, int v, double length, int known, char *support) {
    t->edges = realloc(t->edges, (t->ne + 1) * sizeof(PEdge));
    double val = -1;
    if (support && *support) {
        char *p = strdup(support), *sv = NULL;
        val = 100;
        for (char *x = strtok_r(p, "/", &sv); x; x = strtok_r(NULL, "/", &sv)) {
            char *end;
            double v = strtod(x, &end);
            if (end == x || *end || !isfinite(v)) {
                val = -1;
                break;
            }
            if (v <= 1)
                v *= 100;
            if (v < val)
                val = v;
        }
        free(p);
    }
    t->edges[t->ne++] =
        (PEdge){u, v, length, val, support ? strdup(support) : strdup("-1"), 1, known};
}
static void ws(Parser *p) {
    while (isspace((unsigned char)p->s[p->i]))
        p->i++;
}
static char *label(Parser *p, int internal) {
    ws(p);
    StrBuf b;
    sb_init(&b);
    if (p->s[p->i] == '\'' || p->s[p->i] == '"') {
        char q = p->s[p->i++];
        int closed = 0;
        while (p->s[p->i]) {
            char c = p->s[p->i++];
            if (c == q) {
                if (p->s[p->i] == q) {
                    p->i++;
                    sb_append_ch(&b, q);
                } else {
                    closed = 1;
                    break;
                }
            } else
                sb_append_ch(&b, c);
        }
        if (!closed)
            p->failed = 1;
    } else {
        while (p->s[p->i] && !strchr(":,();", p->s[p->i])) {
            if (internal && p->s[p->i] == '[')
                break;
            sb_append_ch(&b, p->s[p->i++]);
        }
    }
    if (!b.data)
        sb_append(&b, "");
    trim_inplace(b.data);
    return sb_detach(&b);
}
static void comments(Parser *p) {
    ws(p);
    while (p->s[p->i] == '[') {
        int d = 1;
        p->i++;
        while (p->s[p->i] && d) {
            char c = p->s[p->i++];
            if (c == '[')
                d++;
            if (c == ']')
                d--;
        }
        if (d)
            p->failed = 1;
        ws(p);
    }
}
static int subtree(Parser *p, int parent) {
    if (++p->depth > 2048) {
        p->failed = 1;
        --p->depth;
        return -1;
    }
    if (p->t->n >= 2048) {
        p->failed = 1;
        --p->depth;
        return -1;
    }
    ws(p);
    int v = node(p->t), inner = p->s[p->i] == '(';
    if (inner) {
        p->i++;
        int nchild = 0;
        while (!p->failed) {
            subtree(p, v);
            nchild++;
            ws(p);
            char c = p->s[p->i++];
            if (c == ')')
                break;
            if (c != ',') {
                p->failed = 1;
                break;
            }
        }
        if (nchild < 2 && !(p->allow_single_tip_root && parent < 0 && nchild == 1 &&
                            p->t->n == 2 && p->t->nodes[1].leaf))
            p->failed = 1;
    }
    if (p->failed) {
        --p->depth;
        return v;
    }
    char *name = label(p, inner);
    p->t->nodes[v].label = strdup(name);
    p->t->nodes[v].leaf = !inner;
    if (!inner && (!*name || strpbrk(name, "\t\r\n")))
        p->failed = 1;
    comments(p);
    double len = 0;
    int known = 0;
    if (p->s[p->i] == ':') {
        p->i++;
        char *end;
        len = strtod(p->s + p->i, &end);
        if (end == p->s + p->i || !isfinite(len) || len < 0)
            p->failed = 1;
        p->i = (size_t)(end - p->s);
        known = 1;
        comments(p);
    }
    if (parent >= 0)
        edge(p->t, parent, v, len, known, inner ? name : NULL);
    free(name);
    p->depth--;
    return v;
}
static int other(const PEdge *e, int v) {
    return e->u == v ? e->v : e->u;
}
static void distances(Phylo *t) {
    t->dist = calloc((size_t)t->n * t->n, sizeof(double));
    t->hops = calloc((size_t)t->n * t->n, sizeof(int));
    int *stack = malloc(t->n * sizeof(int)), *par = malloc(t->n * sizeof(int));
    for (int s = 0; s < t->n; s++) {
        for (int i = 0; i < t->n; i++)
            par[i] = -2;
        par[s] = -1;
        int count = 1;
        stack[0] = s;
        for (int k = 0; k < count; k++) {
            int v = stack[k];
            for (int e = 0; e < t->ne; e++) {
                PEdge *b = t->edges + e;
                if (!b->active || (b->u != v && b->v != v))
                    continue;
                int w = other(b, v);
                if (par[w] != -2)
                    continue;
                par[w] = v;
                stack[count++] = w;
                t->dist[s * t->n + w] = t->dist[s * t->n + v] + b->length;
                t->hops[s * t->n + w] = t->hops[s * t->n + v] + 1;
            }
        }
    }
    free(stack);
    free(par);
}
static Phylo *parse_tree(const char *text, char *err, size_t size, int allow_single_tip_root) {
    Phylo *t = calloc(1, sizeof(*t));
    Parser p = {text, 0, t, 0, 0, allow_single_tip_root};
    int root = subtree(&p, -1);
    if (p.failed) {
        snprintf(err, size, "invalid_or_oversized_newick");
        phy_free(t);
        return NULL;
    }
    ws(&p);
    if (p.s[p.i] == ';')
        p.i++;
    ws(&p);
    if (p.failed || p.s[p.i] || t->n > 4096) {
        snprintf(err, size, "invalid_or_oversized_newick");
        phy_free(t);
        return NULL;
    }
    /* Remove only the artificial degree-two serialization root. */
    int ed[2], deg = 0;
    for (int i = 0; i < t->ne; i++)
        if (t->edges[i].u == root || t->edges[i].v == root) {
            if (deg < 2)
                ed[deg] = i;
            deg++;
        }
    if (deg == 2) {
        PEdge a = t->edges[ed[0]], b = t->edges[ed[1]];
        t->edges[ed[0]].active = t->edges[ed[1]].active = 0;
        const char *support = a.support < 0            ? b.support_text
                              : b.support < 0          ? a.support_text
                              : a.support <= b.support ? a.support_text
                                                       : b.support_text;
        edge(t, other(&a, root), other(&b, root), a.length + b.length, a.known && b.known,
             (char *)support);
    }
    t->lengths_ok = 1;
    for (int i = 0; i < t->ne; i++)
        if (t->edges[i].active && !t->edges[i].known)
            t->lengths_ok = 0;
    for (int i = 0; i < t->n; i++)
        if (t->nodes[i].leaf) {
            for (int k = 0; k < t->ntip; k++)
                if (!strcmp(t->nodes[t->tips[k]].label, t->nodes[i].label)) {
                    snprintf(err, size, "duplicate_leaf_label");
                    phy_free(t);
                    return NULL;
                }
            t->tips = realloc(t->tips, (t->ntip + 1) * sizeof(int));
            t->tips[t->ntip++] = i;
        }
    /* Stable leaf order also gives stable numerical summation after rerooting. */
    for (int i = 1; i < t->ntip; i++) {
        int v = t->tips[i], j = i;
        while (j && strcmp(t->nodes[t->tips[j - 1]].label, t->nodes[v].label) > 0) {
            t->tips[j] = t->tips[j - 1];
            j--;
        }
        t->tips[j] = v;
    }
    distances(t);
    return t;
}
Phylo *phy_parse(const char *text, char *err, size_t size) {
    return parse_tree(text, err, size, 0);
}

Phylo *phy_parse_nesting_input(const char *text, char *err, size_t size) {
    return parse_tree(text, err, size, 1);
}

void phy_free(Phylo *t) {
    if (!t)
        return;
    for (int i = 0; i < t->n; i++)
        free(t->nodes[i].label);
    for (int i = 0; i < t->ne; i++)
        free(t->edges[i].support_text);
    free(t->nodes);
    free(t->edges);
    free(t->tips);
    free(t->dist);
    free(t->hops);
    free(t->roots);
    free(t);
}
int phy_find(const Phylo *t, const char *s) {
    for (int i = 0; i < t->n; i++)
        if (t->nodes[i].label && !strcmp(t->nodes[i].label, s))
            return i;
    return -1;
}
double phy_distance(const Phylo *t, const char *a, const char *b) {
    int i = phy_find(t, a), j = phy_find(t, b);
    return i < 0 || j < 0 || !t->lengths_ok ? NAN : t->dist[i * t->n + j];
}
static int side(const Phylo *t, int e, int v) {
    const PEdge *b = t->edges + e;
    return t->hops[b->u * t->n + v] < t->hops[b->v * t->n + v];
}
static void pushroot(Phylo *t, int e, double x, double ad) {
    PEdge *b = t->edges + e;
    int v = -1;
    if (x <= 1e-12)
        v = b->u;
    else if (b->length - x <= 1e-12)
        v = b->v;
    /* A root at a vertex shared by several branches is one scenario. */
    if (v >= 0)
        for (int k = 0; k < t->nr; k++)
            if (t->roots[k].node >= 0 && t->dist[v * t->n + t->roots[k].node] == 0)
                return;
    t->roots = realloc(t->roots, (t->nr + 1) * sizeof(PRoot));
    t->roots[t->nr++] = (PRoot){e, v, x, ad};
}
void phy_root(Phylo *t, const RootOptions *o) {
    double *ad = malloc(t->ne * sizeof(double)), *pos = malloc(t->ne * sizeof(double));
    t->best_ad = INFINITY;
    t->relative_window = o ? o->window : 0.05;
    int outgroup = o && o->method && !strcmp(o->method, "outgroup"),
        none = o && o->method && !strcmp(o->method, "none");
    StrVec og;
    sv_init(&og);
    if (outgroup && o->outgroup) {
        FILE *f = fopen(o->outgroup, "r");
        if (f) {
            char *s = NULL;
            size_t n = 0;
            while (getline(&s, &n, f) > 0) {
                trim_inplace(s);
                if (*s && *s != '#')
                    sv_push(&og, s);
            }
            free(s);
            fclose(f);
        }
    }
    int ogvalid = og.len > 0 && og.len < (size_t)t->ntip;
    for (size_t i = 0; i < og.len; i++)
        if (phy_find(t, og.items[i]) < 0)
            ogvalid = 0;
    int *effective = calloc(t->ntip, sizeof(int)), neff = 0;
    for (int i = 0; i < t->ntip; i++) {
        effective[i] = 1;
        for (int j = 0; j < i; j++)
            if (t->dist[t->tips[i] * t->n + t->tips[j]] == 0) {
                effective[i] = 0;
                break;
            }
        neff += effective[i];
    }
    int chosen = -1;
    for (int e = 0; e < t->ne; e++) {
        ad[e] = NAN;
        pos[e] = 0;
        PEdge *b = t->edges + e;
        if (!b->active)
            continue;
        if (outgroup && ogvalid) {
            int n0 = 0, n1 = 0, o0 = 0, o1 = 0;
            for (int i = 0; i < t->ntip; i++) {
                int v = t->tips[i], s = side(t, e, v), g = sv_contains(&og, t->nodes[v].label);
                if (s) {
                    n0++;
                    o0 += g;
                } else {
                    n1++;
                    o1 += g;
                }
            }
            if ((n0 == o0 && o1 == 0) || (n1 == o1 && o0 == 0))
                chosen = e;
        }
        if (!t->lengths_ok || none || outgroup || neff < 3)
            continue;
        double num = 0, den = 0;
        for (int i = 0; i < t->ntip; i++)
            for (int j = i + 1; j < t->ntip; j++) {
                if (!effective[i] || !effective[j])
                    continue;
                int u = t->tips[i], v = t->tips[j];
                double d = t->dist[u * t->n + v];
                if (d <= 0 || side(t, e, u) == side(t, e, v))
                    continue;
                double diff = t->dist[b->u * t->n + u] - t->dist[b->u * t->n + v];
                if (!side(t, e, u))
                    diff = -diff;
                num += diff / (d * d);
                den += 1 / (d * d);
            }
        double x = den > 0 ? -num / (2 * den) : 0;
        x = fmin(b->length, fmax(0, x));
        pos[e] = x;
        double sum = 0;
        int pairs = 0;
        for (int i = 0; i < t->ntip; i++)
            for (int j = i + 1; j < t->ntip; j++) {
                if (!effective[i] || !effective[j])
                    continue;
                int u = t->tips[i], v = t->tips[j];
                double d = t->dist[u * t->n + v];
                if (d <= 0)
                    continue;
                double diff = t->dist[b->u * t->n + u] - t->dist[b->u * t->n + v];
                if (side(t, e, u) != side(t, e, v))
                    diff += side(t, e, u) ? 2 * x : -2 * x;
                sum += (diff / d) * (diff / d);
                pairs++;
            }
        if (pairs) {
            ad[e] = sqrt(sum / pairs);
            if (ad[e] < t->best_ad)
                t->best_ad = ad[e];
        }
    }
    if (outgroup && chosen >= 0) {
        pushroot(t, chosen, t->edges[chosen].length / 2, NAN);
        snprintf(t->status, sizeof(t->status), "outgroup");
    } else if (!outgroup && !none && isfinite(t->best_ad)) {
        for (int e = 0; e < t->ne; e++)
            if (t->edges[e].active && ad[e] <= t->best_ad * (1 + t->relative_window) + 1e-12)
                pushroot(t, e, pos[e], ad[e]);
        snprintf(t->status, sizeof(t->status), "mad_%s", t->nr == 1 ? "unique" : "ambiguous");
    } else {
        for (int e = 0; e < t->ne; e++)
            if (t->edges[e].active)
                pushroot(t, e, t->edges[e].length > 0 ? t->edges[e].length / 2 : 0, NAN);
        snprintf(t->status, sizeof(t->status), "%s",
                 outgroup               ? "outgroup_unavailable"
                 : none                 ? "unrooted_sensitivity"
                 : !t->lengths_ok       ? "missing_branch_lengths"
                 : neff < 3 && neff > 1 ? "insufficient_effective_tips"
                                        : "zero_distance_tree");
    }
    t->best = 0;
    for (int k = 1; k < t->nr; k++)
        if (t->roots[k].ad < t->roots[t->best].ad)
            t->best = k;
    free(effective);
    free(ad);
    free(pos);
    sv_free(&og);
}
void phy_splits(Phylo *t, const char *query, StrVec *out) {
    int q = phy_find(t, query);
    if (q < 0)
        return;
    /* Query-centred edge splits retain candidates independently of root choice. */
    for (int e = 0; e < t->ne; e++) {
        PEdge *b = t->edges + e;
        if (!b->active || t->nodes[b->u].leaf || t->nodes[b->v].leaf)
            continue;
        StrBuf a, c, r;
        sb_init(&a);
        sb_init(&c);
        sb_init(&r);
        for (int i = 0; i < t->ntip; i++) {
            int v = t->tips[i];
            StrBuf *s = side(t, e, v) == side(t, e, q) ? &a : &c;
            if (s->len)
                sb_append(s, ", ");
            sb_append(s, t->nodes[v].label);
        }
        char id[32];
        snprintf(id, sizeof(id), "edge_%d", e);
        sb_append(&r, id);
        sb_append_ch(&r, '\t');
        sb_append(&r, b->support_text);
        sb_append(&r, "\t[");
        sb_append(&r, a.data);
        sb_append(&r, "]\t[");
        sb_append(&r, c.data);
        sb_append_ch(&r, ']');
        sv_push_owned(out, sb_detach(&r));
        sb_free(&a);
        sb_free(&c);
    }
}
static void quoted(StrBuf *b, const char *s) {
    sb_append_ch(b, '\'');
    for (; *s; s++) {
        sb_append_ch(b, *s);
        if (*s == '\'')
            sb_append_ch(b, '\'');
    }
    sb_append_ch(b, '\'');
}
static void emit(const Phylo *t, int v, int parent, int blocked, StrBuf *s) {
    if (t->nodes[v].leaf) {
        quoted(s, t->nodes[v].label);
        return;
    }
    sb_append_ch(s, '(');
    int n = 0;
    for (int e = 0; e < t->ne; e++) {
        const PEdge *b = t->edges + e;
        if (!b->active || e == blocked || (b->u != v && b->v != v))
            continue;
        int w = other(b, v);
        if (w == parent)
            continue;
        if (n++)
            sb_append_ch(s, ',');
        emit(t, w, v, blocked, s);
        if (!t->nodes[w].leaf && b->support >= 0)
            sb_append(s, b->support_text);
        if (b->known) {
            char a[80];
            snprintf(a, sizeof(a), ":%.17g", b->length);
            sb_append(s, a);
        }
    }
    sb_append_ch(s, ')');
}
char *phy_newick(const Phylo *t, int k) {
    StrBuf s;
    sb_init(&s);
    if (k < 0 || k >= t->nr)
        return strdup("");
    PRoot r = t->roots[k];
    PEdge b = t->edges[r.edge];
    if (r.node >= 0 && !t->nodes[r.node].leaf)
        emit(t, r.node, -1, -1, &s);
    else {
        sb_append_ch(&s, '(');
        emit(t, b.u, -1, r.edge, &s);
        if (!t->nodes[b.u].leaf && b.support >= 0)
            sb_append(&s, b.support_text);
        char a[80];
        if (b.known) {
            snprintf(a, sizeof(a), ":%.17g", r.offset);
            sb_append(&s, a);
        }
        sb_append_ch(&s, ',');
        emit(t, b.v, -1, r.edge, &s);
        if (!t->nodes[b.v].leaf && b.support >= 0)
            sb_append(&s, b.support_text);
        if (b.known) {
            snprintf(a, sizeof(a), ":%.17g", b.length - r.offset);
            sb_append(&s, a);
        }
        sb_append_ch(&s, ')');
    }
    sb_append_ch(&s, ';');
    return sb_detach(&s);
}

const char *tax_canonical(const Taxonomy *t, const char *id) {
    for (int k = 0; id && k < 256; k++) {
        const char *p = sm_get(&t->merged, id);
        if (!p)
            return sm_get(&t->tax_id_parent, id) ? id : NULL;
        if (!strcmp(id, p))
            return NULL;
        id = p;
    }
    return NULL;
}
int tax_path(const Taxonomy *t, const char *label, StrVec *p) {
    const char *id = strstr(label, "@@");
    id = id ? id + 2 : label;
    char buf[64];
    size_t n = strspn(id, "0123456789");
    if (!n || n >= sizeof(buf))
        return 0;
    memcpy(buf, id, n);
    buf[n] = 0;
    id = tax_canonical(t, buf);
    if (!id) {
        /* Fallback for retired NCBI delnodes.dmp taxids on taxonomy-prefixed leaves
           (<Kingdom>--<Phylum>--<Species>...@@<delnode>): resolve Phylum or Kingdom name. */
        const char *d1 = strstr(label, "--");
        const char *d2 = d1 ? strstr(d1 + 2, "--") : NULL;
        if (d1 && d2 && d2 > d1 + 2 && (size_t)(d2 - (d1 + 2)) < sizeof(buf)) {
            char pbuf[64];
            size_t plen = (size_t)(d2 - (d1 + 2));
            memcpy(pbuf, d1 + 2, plen);
            pbuf[plen] = 0;
            const char *ptid = sm_get(&t->name_id, pbuf);
            if (ptid)
                id = tax_canonical(t, ptid);
        }
        if (!id && d1 && (size_t)(d1 - label) < sizeof(buf)) {
            char kbuf[64];
            size_t klen = (size_t)(d1 - label);
            memcpy(kbuf, label, klen);
            kbuf[klen] = 0;
            const char *dot = strrchr(kbuf, '.');
            const char *klook = dot ? dot + 1 : kbuf;
            if (!strcmp(klook, "Chromalveolate"))
                klook = "Sar";
            const char *ktid = sm_get(&t->name_id, klook);
            if (ktid)
                id = tax_canonical(t, ktid);
        }
    }
    for (int k = 0; id && k < 256; k++) {
        if (sv_contains(p, id))
            return 0;
        sv_push(p, id);
        if (!strcmp(id, "1"))
            return 1;
        id = sm_get(&t->tax_id_parent, id);
    }
    return 0;
}
static char *lca_group(Taxonomy *tax, const StrVec *g) {
    StrVec anc;
    sv_init(&anc);
    tax_find_ancestor(tax, g, &anc);
    char *s = strdup(anc.len ? anc.items[anc.len - 1] : "NA");
    sv_free(&anc);
    return s;
}
static int uf(int *a, int i) {
    while (a[i] != i) {
        a[i] = a[a[i]];
        i = a[i];
    }
    return i;
}
static int local_spine_unique_bg(const Phylo *t, const int *ds, const int *par, const int *mask,
                                 const int *cls, char **tids, int n, int fg_lca, int bg) {
    if (fg_lca < 0 || (mask[fg_lca] & 4))
        return 0;
    int *on_spine_above = calloc(n, sizeof(int));
    int has_spine = 0;
    for (int anc = par[fg_lca]; anc >= 0 && !(mask[anc] & 4); anc = par[anc]) {
        on_spine_above[anc] = 1;
        has_spine = 1;
    }
    if (!has_spine) {
        free(on_spine_above);
        return 0;
    }
    StrMap owners;
    sm_init(&owners);
    StrVec ub;
    sv_init(&ub);
    for (int i = 0; i < t->ntip; i++) {
        if (cls[i] != bg)
            continue;
        int z = ds[t->tips[i]];
        while (ds[z] != z)
            z = ds[z];
        while (par[z] >= 0 && mask[par[z]] == bg)
            z = par[z];
        if (par[z] >= 0 && on_spine_above[par[z]]) {
            char s[32];
            snprintf(s, sizeof(s), "%d", z);
            const char *prev = sm_get(&owners, tids[i]);
            if (!prev)
                sm_put(&owners, tids[i], s);
            else if (strcmp(prev, s))
                sm_put(&owners, tids[i], "multiple");
        }
    }
    StrVec keys;
    sv_init(&keys);
    sm_keys(&owners, &keys);
    for (size_t i = 0; i < keys.len; i++) {
        const char *s = sm_get(&owners, keys.items[i]);
        if (strcmp(s, "multiple") && !sv_contains(&ub, s))
            sv_push(&ub, s);
    }
    int count_ub = (int)ub.len;
    sv_free(&keys);
    sm_free(&owners);
    sv_free(&ub);
    free(on_spine_above);
    return count_ub;
}

#include <pthread.h>
static StrMap g_tip_taxa_override;
static pthread_once_t g_tip_taxa_once = PTHREAD_ONCE_INIT;

static void load_tip_taxa_once(void) {
    sm_init(&g_tip_taxa_override);
    const char *fp = getenv("HGT_FACTOR_B_TIP_TAXA_FILE");
    if (!fp || !*fp)
        return;
    FILE *f = fopen(fp, "r");
    if (!f)
        return;
    char *line = NULL;
    size_t cap = 0;
    while (getline(&line, &cap, f) > 0) {
        size_t L = strlen(line);
        while (L && (line[L - 1] == '\n' || line[L - 1] == '\r'))
            line[--L] = 0;
        if (!L || line[0] == '#')
            continue;
        char *tab = strchr(line, '\t');
        if (!tab)
            continue;
        *tab++ = 0;
        if (*line && *tab)
            sm_put(&g_tip_taxa_override, line, tab);
    }
    free(line);
    fclose(f);
}

static void ensure_tip_taxa_loaded(void) {
    pthread_once(&g_tip_taxa_once, load_tip_taxa_once);
}

/* Root the contracted topology. Copies in a pure taxonomic clade form one
 * component; extra copies elsewhere do not trigger a blanket tree rejection. */
static int vote_at_root(const Phylo *t, PRoot root, const int *cls, char **tids, double cutoff) {
    int n = t->n + 1, *ds = malloc(n * sizeof(int)), *par = malloc(n * sizeof(int)),
        *order = malloc(n * sizeof(int)), *mask = calloc(n, sizeof(int));
    for (int i = 0; i < n; i++) {
        ds[i] = i;
        par[i] = -2;
    }
    for (int e = 0; e < t->ne; e++) {
        PEdge b = t->edges[e];
        if (b.active && !t->nodes[b.u].leaf && !t->nodes[b.v].leaf &&
            (b.length == 0 || b.support < cutoff || b.support <= 0))
            ds[uf(ds, b.u)] = uf(ds, b.v);
    }
    PEdge re = t->edges[root.edge];
    int u = uf(ds, re.u), v = uf(ds, re.v), rt;
    if (root.node >= 0)
        rt = uf(ds, root.node);
    else
        rt = u == v ? u : t->n;
    int count = 1;
    order[0] = rt;
    par[rt] = -1;
    for (int k = 0; k < count; k++) {
        int z = order[k];
        if (z == t->n) {
            par[u] = z;
            order[count++] = u;
            if (v != u) {
                par[v] = z;
                order[count++] = v;
            }
            continue;
        }
        for (int e = 0; e < t->ne; e++) {
            PEdge b = t->edges[e];
            if (!b.active || (rt == t->n && e == root.edge))
                continue;
            int a = uf(ds, b.u), c = uf(ds, b.v);
            if (a == c || (a != z && c != z))
                continue;
            int w = a == z ? c : a;
            if (par[w] != -2)
                continue;
            par[w] = z;
            order[count++] = w;
        }
    }
    for (int i = 0; i < t->ntip; i++)
        mask[uf(ds, t->tips[i])] |= cls[i];
    for (int k = count - 1; k > 0; k--)
        mask[par[order[k]]] |= mask[order[k]];
    int qblock = 0, pblock = 0, mixed = -1, qlca = -1, plca = -1;
    /* Deepest common ancestor of all Q and P leaves. Other lineages inside
       this region preclude the simple two-lineage interpretation. */
    int nq = 0, np = 0;
    for (int i = 0; i < t->ntip; i++) {
        nq += cls[i] == 1;
        np += cls[i] == 2;
    }
    int *qc = calloc(n, sizeof(int)), *pc = calloc(n, sizeof(int));
    for (int i = 0; i < t->ntip; i++) {
        int v0 = uf(ds, t->tips[i]);
        qc[v0] += cls[i] == 1;
        pc[v0] += cls[i] == 2;
    }
    for (int k = count - 1; k >= 0; k--) {
        int z = order[k];
        if (qc[z] == nq && pc[z] == np && nq && np && mixed < 0)
            mixed = z;
        if (qc[z] == nq && nq && qlca < 0)
            qlca = z;
        if (pc[z] == np && np && plca < 0)
            plca = z;
        if (par[z] >= 0) {
            qc[par[z]] += qc[z];
            pc[par[z]] += pc[z];
        }
    }
    for (int k = 0; k < count; k++) {
        int z = order[k];
        if (mask[z] == 1 && (par[z] < 0 || mask[par[z]] != 1))
            qblock++;
        if (mask[z] == 2 && (par[z] < 0 || mask[par[z]] != 2))
            pblock++;
    }
    int result = 0;
    const char *audit_ev = getenv("HGT_DIRECTION_MEMBER_AUDIT");
    int exact_ev = !audit_ev || strcmp(audit_ev, "0") != 0;
    const char *fa_env = getenv("HGT_FACTOR_A_LOCAL_SPINE");
    int use_fa = exact_ev && (!fa_env || strcmp(fa_env, "0") != 0);
    if (use_fa) {
        int q_in_p = local_spine_unique_bg(t, ds, par, mask, cls, tids, n, qlca, 2) >= 2;
        int p_in_q = local_spine_unique_bg(t, ds, par, mask, cls, tids, n, plca, 1) >= 2;
        if (q_in_p && !p_in_q)
            result = 1;
        else if (p_in_q && !q_in_p)
            result = 2;
    } else {
        int bg = qblock == 1 && pblock > 1 ? 2 : pblock == 1 && qblock > 1 ? 1 : 0;
        /* At least two independent background taxa, occurring in distinct pure
           components. Repeated copies of one taxid cannot supply this evidence. */
        StrMap owners;
        sm_init(&owners);
        StrVec unique_blocks;
        sv_init(&unique_blocks);
        if (bg && mixed >= 0 && !(mask[mixed] & 4)) {
            for (int i = 0; i < t->ntip; i++)
                if (cls[i] == bg) {
                    int z = uf(ds, t->tips[i]);
                    while (par[z] >= 0 && mask[par[z]] == bg)
                        z = par[z];
                    char s[32];
                    snprintf(s, sizeof(s), "%d", z);
                    const char *prev = sm_get(&owners, tids[i]);
                    if (!prev)
                        sm_put(&owners, tids[i], s);
                    else if (strcmp(prev, s))
                        sm_put(&owners, tids[i], "multiple");
                }
            StrVec keys;
            sv_init(&keys);
            sm_keys(&owners, &keys);
            for (size_t i = 0; i < keys.len; i++) {
                const char *s = sm_get(&owners, keys.items[i]);
                if (strcmp(s, "multiple") && !sv_contains(&unique_blocks, s))
                    sv_push(&unique_blocks, s);
            }
            sv_free(&keys);
            if (unique_blocks.len >= 2)
                result = bg == 2 ? 1 : 2; /* 1 receptor; 2 donor */
        }
        sm_free(&owners);
        sv_free(&unique_blocks);
    }
    free(ds);
    free(par);
    free(order);
    free(mask);
    free(qc);
    free(pc);
    return result;
}
static int vote(Phylo *t, int r, const int *cls, char **tids, double cutoff) {
    return vote_at_root(t, t->roots[r], cls, tids, cutoff);
}
/* TSV-safe JSON evidence of exact candidate members, not LCA-expanded tips. */
static void member_json_string(StrBuf *out, const char *s) {
    sb_append_ch(out, '"');
    for (const unsigned char *p = (const unsigned char *)s; *p; p++) {
        if (*p == '"' || *p == '\\') {
            sb_append_ch(out, '\\'); sb_append_ch(out, *p);
        } else if (*p < 32) {
            char escaped[7]; snprintf(escaped, sizeof(escaped), "\\u%04x", *p); sb_append(out, escaped);
        } else sb_append_ch(out, *p);
    }
    sb_append_ch(out, '"');
}
static void member_json_array(StrBuf *out, const char *query, const StrVec *members) {
    sb_append_ch(out, '['); int count = 0;
    if (query) { member_json_string(out, query); count++; }
    for (size_t i = 0; i < members->len; i++) {
        if (count++) sb_append_ch(out, ',');
        member_json_string(out, members->items[i]);
    }
    sb_append_ch(out, ']');
}
int phy_direction(Phylo *t, Taxonomy *tax, const char *query, const StrVec *partner,
                  const StrVec *host, double cutoff, char **metadata) {
    StrVec qg, qpg;
    sv_init(&qg);
    sv_init(&qpg);
    sv_push(&qg, query);
    sv_push(&qpg, query);
    for (size_t i = 0; i < host->len; i++) {
        sv_push(&qg, host->items[i]);
        sv_push(&qpg, host->items[i]);
    }
    for (size_t i = 0; i < partner->len; i++)
        sv_push(&qpg, partner->items[i]);
    char *q = lca_group(tax, &qg), *p = lca_group(tax, partner), *qp_lca = lca_group(tax, &qpg);
    sv_free(&qg);
    sv_free(&qpg);
    /* Use exact candidate members by default; explicit 0 reproduces legacy mode. */
    const char *audit_env = getenv("HGT_DIRECTION_MEMBER_AUDIT");
    int exact_audit = !audit_env || strcmp(audit_env, "0") != 0;
    int valid = strcmp(q, "NA") && strcmp(p, "NA"), overlap = 0;
    StrVec qp, pp;
    sv_init(&qp);
    sv_init(&pp);
    if (!tax_path(tax, q, &qp) || !tax_path(tax, p, &pp))
        valid = 0;
    overlap = sv_contains(&qp, p) || sv_contains(&pp, q);
    ensure_tip_taxa_loaded();
    int *cls = calloc(t->ntip, sizeof(int));
    char **tids = calloc(t->ntip, sizeof(char *));
    char *tip_dom = calloc(t->ntip, sizeof(char));
    char **tip_phy = calloc(t->ntip, sizeof(char *));
    int *in_q_clade = calloc(t->ntip, sizeof(int));
    int *in_p_clade = calloc(t->ntip, sizeof(int));
    int *in_qp_clade = calloc(t->ntip, sizeof(int));
    StrVec q_phyla, p_phyla;
    sv_init(&q_phyla);
    sv_init(&p_phyla);
    for (int i = 0; i < t->ntip; i++) {
        StrVec path;
        sv_init(&path);
        const char *tip_lbl = t->nodes[t->tips[i]].label;
        int in_query_tip = !strcmp(tip_lbl, query) || sv_contains(host, tip_lbl);
        int in_partner_tip = sv_contains(partner, tip_lbl);
        if (!tax_path(tax, tip_lbl, &path)) {
            if (in_query_tip || in_partner_tip || !exact_audit)
                valid = 0;
        }
        in_q_clade[i] = sv_contains(&path, q);
        in_p_clade[i] = sv_contains(&path, p);
        in_qp_clade[i] = strcmp(qp_lca, "NA") ? sv_contains(&path, qp_lca) : 1;
        cls[i] = in_q_clade[i] ? 1 : in_p_clade[i] ? 2 : 4;
        if (exact_audit) {
            int in_query = !strcmp(tip_lbl, query) || sv_contains(host, tip_lbl);
            int in_partner = sv_contains(partner, tip_lbl);
            if (in_query && in_partner) valid = 0;
            cls[i] = in_query ? 1 : in_partner ? 2 : 4;
        }
        tip_dom[i] = sv_contains(&path, "2")      ? 'B'
                     : sv_contains(&path, "2157")  ? 'A'
                     : sv_contains(&path, "2759")  ? 'E'
                     : sv_contains(&path, "10239") ? 'V'
                                                   : 'O';
        const char *p_tid = "NONE";
        for (size_t k = 0; k < path.len; k++) {
            const char *rk = sm_get(&tax->keynodes, path.items[k]);
            if (rk && !strcmp(rk, "phylum")) {
                p_tid = path.items[k];
                break;
            }
        }
        tip_phy[i] = strdup(p_tid);
        if (cls[i] == 1 && strcmp(p_tid, "NONE") && !sv_contains(&q_phyla, p_tid))
            sv_push(&q_phyla, p_tid);
        if (cls[i] == 2 && strcmp(p_tid, "NONE") && !sv_contains(&p_phyla, p_tid))
            sv_push(&p_phyla, p_tid);
        const char *gtdb_override = sm_get(&g_tip_taxa_override, tip_lbl);
        tids[i] = strdup(gtdb_override ? gtdb_override : (path.len ? path.items[0] : "NA"));
        sv_free(&path);
    }
    int rec = 0, don = 0, best_mad_vote = 0;
    StrBuf detail;
    sb_init(&detail);
    for (int k = 0; k < t->nr; k++) {
        int v = valid && (!overlap || exact_audit) ? vote(t, k, cls, tids, cutoff) : 0;
        if (k == t->best)
            best_mad_vote = v;
        rec += v == 1;
        don += v == 2;
        char row[200];
        PRoot r = t->roots[k];
        snprintf(row, sizeof(row), "%s%d:%d:%.12g:%.12g:%s", k ? ";" : "", k, r.edge, r.offset,
                 r.ad,
                 v == 1   ? "asReceptor"
                 : v == 2 ? "asDonor"
                          : "unresolved");
        sb_append(&detail, row);
    }
    int role = rec == t->nr && t->nr ? 1 : don == t->nr && t->nr ? 2 : 0;
    /* Failed requested outgroup or unusable lengths cannot silently become a
       successful rooted inference, even if an all-edge check happens to agree. */
    if (!strncmp(t->status, "outgroup_unavailable", 20) ||
        !strcmp(t->status, "zero_distance_tree") || !strcmp(t->status, "missing_branch_lengths") ||
        !strcmp(t->status, "insufficient_effective_tips"))
        role = 0;
    const char *reason = !valid       ? "missing_taxonomy"
                         : overlap && !exact_audit ? "overlapping_taxonomic_boundaries"
                         : role       ? "consistent_rooted_nesting"
                         : rec && don ? "root_direction_conflict"
                         : rec || don ? "some_roots_uninformative"
                                      : "no_resolved_two_lineage_nesting";

    /* Factor C: Species-tree-supported monophyletic external outgroup sensitivity check!
       Production default in S4a: fc_mode=1 (strict MAD + outgroup agreement; root flip -> unresolved)
       when MAD rooting is active and exact_audit+FactorA are enabled; explicit 0 disables, 2 enables outgroup-assist. */
    const char *fa_top = getenv("HGT_FACTOR_A_LOCAL_SPINE");
    int use_fa_top = exact_audit && (!fa_top || strcmp(fa_top, "0") != 0);
    const char *fc_env = getenv("HGT_FACTOR_C_AUTO_OUTGROUP");
    int fc_mode = !exact_audit ? 0
                  : fc_env     ? (*fc_env == '2' ? 2 : *fc_env == '1' ? 1 : 0)
                               : (use_fa_top && !strncmp(t->status, "mad_", 4) ? 1 : 0);
    if ((fc_mode == 1 || fc_mode == 2) && valid && (!overlap || exact_audit)) {
        int og_total = 0, og_rec = 0, og_don = 0;
        int interdomain_qp = (!strcmp(qp_lca, "131567") || !strcmp(qp_lca, "1"));
        for (int e = 0; e < t->ne; e++) {
            PEdge b = t->edges[e];
            if (!b.active || t->nodes[b.u].leaf || t->nodes[b.v].leaf || b.support < cutoff)
                continue;
            /* Check both sides s=0 and s=1 of internal edge e for pure external monophyletic OG */
            for (int s_want = 0; s_want <= 1; s_want++) {
                int n_og = 0, bad = 0;
                StrVec og_tips;
                sv_init(&og_tips);
                for (int i = 0; i < t->ntip; i++) {
                    int s_tip = side(t, e, t->tips[i]);
                    if (s_tip != s_want)
                        continue;
                    n_og++;
                    if (cls[i] != 4 || in_q_clade[i] || in_p_clade[i]) {
                        bad = 1;
                        break;
                    }
                    if (!interdomain_qp) {
                        if (in_qp_clade[i]) {
                            bad = 1;
                            break;
                        }
                    } else {
                        /* Interdomain (Prok <-> Euk): OG must be prokaryotic & phylum-disjoint from Q and P, never Euk/Virus! */
                        if ((tip_dom[i] != 'B' && tip_dom[i] != 'A') ||
                            !strcmp(tip_phy[i], "NONE") ||
                            sv_contains(&q_phyla, tip_phy[i]) ||
                            sv_contains(&p_phyla, tip_phy[i])) {
                            bad = 1;
                            break;
                        }
                    }
                    sv_push(&og_tips, t->nodes[t->tips[i]].label);
                }
                if (!bad && n_og >= 2) {
                    char *og_lca = lca_group(tax, &og_tips);
                    /* Ensure OG itself is a coherent clade (not cellular organisms / all Bacteria) and does not ancestrize q or p */
                    if (strcmp(og_lca, "NA") && strcmp(og_lca, "1") && strcmp(og_lca, "131567") &&
                        (!interdomain_qp || strcmp(og_lca, "2")) &&
                        !sv_contains(&qp, og_lca) && !sv_contains(&pp, og_lca)) {
                        PRoot og_rt = {e, -1, b.length > 0 ? b.length / 2.0 : 0.0, NAN};
                        int v_og = vote_at_root(t, og_rt, cls, tids, cutoff);
                        og_total++;
                        og_rec += (v_og == 1);
                        og_don += (v_og == 2);
                    }
                    free(og_lca);
                }
                sv_free(&og_tips);
            }
        }
        if (role == 1 && og_don > 0) {
            role = 0;
            reason = "outgroup_root_flip_veto";
        } else if (role == 2 && og_rec > 0) {
            role = 0;
            reason = "outgroup_root_flip_veto";
        } else if (role == 0 && og_total > 0) {
            int req_mad = (fc_mode == 1);
            if (og_rec == og_total && don == 0 && (!req_mad || (rec > 0 && best_mad_vote == 1))) {
                role = 1;
                reason = "consistent_outgroup_and_mad";
            } else if (og_don == og_total && rec == 0 && (!req_mad || (don > 0 && best_mad_vote == 2))) {
                role = 2;
                reason = "consistent_outgroup_and_mad";
            }
        }
    }
    sv_free(&qp);
    sv_free(&pp);
    sv_free(&q_phyla);
    sv_free(&p_phyla);
    free(qp_lca);
    free(tip_dom);
    for (int i = 0; i < t->ntip; i++)
        free(tip_phy[i]);
    free(tip_phy);
    free(in_q_clade);
    free(in_p_clade);
    free(in_qp_clade);
    char buf[1024];
    double score = t->nr ? (double)(rec > don ? rec : don) / t->nr : 0;
    const char *method_tag = !exact_audit               ? "native-rooted-nesting-v1"
                             : (!use_fa_top && !fc_mode) ? "experimental-exact-members-v1"
                             : fc_mode == 2              ? "s4b-local-spine-outgroup-assist-v1"
                                                         : "s4a-local-spine-strict-v1";
    snprintf(buf, sizeof(buf),
             "%s\t%s\t%s\t%s\t%s\t%s\t%s\t%.6f\tNA\t%d\t%d\t%d\t%d\t%s\t%."
             "8g\t%.6g\t%s",
             method_tag,
             role ? "conditional" : "unresolved", reason, q, p,
             role == 1   ? p
             : role == 2 ? q
                         : "NA",
             role == 1   ? q
             : role == 2 ? p
                         : "NA",
             score, t->nr, rec + don, rec, don, t->status, isfinite(t->best_ad) ? t->best_ad : NAN,
             t->relative_window,
             rec > don   ? "asReceptor"
             : don > rec ? "asDonor"
                         : "unresolved");
    StrBuf result;
    sb_init(&result);
    sb_append(&result, buf);
    sb_append_ch(&result, '\t');
    sb_append(&result, detail.data);
    char tail[128];
    snprintf(tail, sizeof(tail), "\t%.6g\t%d", cutoff, t->ntip);
    sb_append(&result, tail);
    sb_free(&detail);
    StrVec donor_path;
    sv_init(&donor_path);
    const char *phylum = "NA";
    if (role && tax_path(tax, role == 1 ? p : q, &donor_path)) {
        for (size_t k = 0; k < donor_path.len; k++) {
            const char *rank = sm_get(&tax->keynodes, donor_path.items[k]);
            if (rank && !strcmp(rank, "phylum")) {
                const char *name = sm_get(&tax->id_name, donor_path.items[k]);
                if (name)
                    phylum = name;
                break;
            }
        }
    }
    sb_append_ch(&result, '\t');
    sb_append(&result, phylum);
    sv_free(&donor_path);
    sb_append_ch(&result, '\t');
    member_json_array(&result, query, host);
    sb_append_ch(&result, '\t');
    member_json_array(&result, NULL, partner);
    *metadata = sb_detach(&result);
    free(q);
    free(p);
    free(cls);
    for (int i = 0; i < t->ntip; i++)
        free(tids[i]);
    free(tids);
    return role;
}
