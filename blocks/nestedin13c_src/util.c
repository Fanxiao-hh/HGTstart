/* util.c — data structures and Java-String-compatible helpers. */
#include "nestedin13.h"
#include <stdlib.h>
#include <string.h>
#include <stdio.h>
#include <math.h>

/* ---------------- StrBuf ---------------- */
void sb_init(StrBuf *b){ b->data=NULL; b->len=0; b->cap=0; }
static void sb_grow(StrBuf *b, size_t need){
    if(b->cap >= need) return;
    size_t ncap = b->cap ? b->cap : 64;
    while(ncap < need) ncap <<= 1;
    b->data = realloc(b->data, ncap);
    b->cap = ncap;
}
void sb_append_n(StrBuf *b, const char *s, size_t n){
    sb_grow(b, b->len + n + 1);
    memcpy(b->data + b->len, s, n);
    b->len += n;
    b->data[b->len] = '\0';
}
void sb_append(StrBuf *b, const char *s){ if(s) sb_append_n(b, s, strlen(s)); }
void sb_append_ch(StrBuf *b, char c){ sb_append_n(b, &c, 1); }
void sb_free(StrBuf *b){ free(b->data); b->data=NULL; b->len=b->cap=0; }
char *sb_detach(StrBuf *b){ char *d=b->data; b->data=NULL; b->len=b->cap=0; return d; }

/* ---------------- StrVec ---------------- */
void sv_init(StrVec *v){ v->items=NULL; v->len=0; v->cap=0; }
void sv_push(StrVec *v, const char *s){ sv_push_owned(v, strdup(s)); }
void sv_push_owned(StrVec *v, char *s){
    if(v->len == v->cap){
        size_t ncap = v->cap ? v->cap*2 : 16;
        v->items = realloc(v->items, ncap*sizeof(char*));
        v->cap = ncap;
    }
    v->items[v->len++] = s;
}
void sv_free(StrVec *v){
    for(size_t i=0;i<v->len;i++) free(v->items[i]);
    free(v->items); v->items=NULL; v->len=v->cap=0;
}
int sv_contains(const StrVec *v, const char *s){
    for(size_t i=0;i<v->len;i++) if(strcmp(v->items[i],s)==0) return 1;
    return 0;
}
static int cmp_str(const void *a, const void *b){
    const char *x = *(const char *const*)a, *y = *(const char *const*)b;
    return strcmp(x,y);
}
void sv_sort(StrVec *v){ qsort(v->items, v->len, sizeof(char*), cmp_str); }
void sv_remove_at(StrVec *v, size_t i){
    free(v->items[i]);
    memmove(&v->items[i], &v->items[i+1], (v->len-i-1)*sizeof(char*));
    v->len--;
}

/* ---------------- hashing ---------------- */
static uint64_t fnv1a(const char *s){
    uint64_t h = 1469598103934665603ULL;
    while(*s){ h ^= (unsigned char)*s++; h *= 1099511628211ULL; }
    return h;
}
static size_t hash_idx(uint64_t h, size_t cap){ return (size_t)(h & (cap-1)); }

/* ---------------- StrMap ---------------- */
void sm_init(StrMap *m){ m->keys=NULL; m->vals=NULL; m->cap=0; m->count=0; }
static void sm_resize(StrMap *m, size_t ncap){
    char **nk = calloc(ncap, sizeof(char*));
    char **nv = calloc(ncap, sizeof(char*));
    for(size_t i=0;i<m->cap;i++){
        if(!m->keys[i]) continue;
        uint64_t h = fnv1a(m->keys[i]);
        size_t j = hash_idx(h, ncap);
        while(nk[j]) j = (j+1)&(ncap-1);
        nk[j]=m->keys[i]; nv[j]=m->vals[i];
    }
    free(m->keys); free(m->vals);
    m->keys=nk; m->vals=nv; m->cap=ncap;
}
void sm_put(StrMap *m, const char *k, const char *v){ sm_put_owned(m, strdup(k), strdup(v)); }
void sm_put_owned(StrMap *m, char *k, char *v){
    if(m->cap==0) sm_resize(m, 64);
    if((m->count+1)*10 >= m->cap*7) sm_resize(m, m->cap*2);
    uint64_t h = fnv1a(k);
    size_t j = hash_idx(h, m->cap);
    while(m->keys[j]){
        if(strcmp(m->keys[j], k)==0){
            free(m->vals[j]); m->vals[j]=v; free(k);
            return;
        }
        j = (j+1)&(m->cap-1);
    }
    m->keys[j]=k; m->vals[j]=v; m->count++;
}
const char *sm_get(const StrMap *m, const char *k){
    if(m->cap==0) return NULL;
    uint64_t h = fnv1a(k);
    size_t j = hash_idx(h, m->cap);
    while(m->keys[j]){
        if(strcmp(m->keys[j],k)==0) return m->vals[j];
        j = (j+1)&(m->cap-1);
    }
    return NULL;
}
int sm_contains(const StrMap *m, const char *k){ return sm_get(m,k)!=NULL; }
size_t sm_size(const StrMap *m){ return m->count; }
void sm_free(StrMap *m){
    for(size_t i=0;i<m->cap;i++){ free(m->keys[i]); free(m->vals[i]); }
    free(m->keys); free(m->vals); m->keys=NULL; m->vals=NULL; m->cap=m->count=0;
}
void sm_keys(StrMap *m, StrVec *out){
    for(size_t i=0;i<m->cap;i++) if(m->keys[i]) sv_push(out, m->keys[i]);
}

/* ---------------- DblMap ---------------- */
void dm_init(DblMap *m){ m->keys=NULL; m->vals=NULL; m->cap=0; m->count=0; }
static void dm_resize(DblMap *m, size_t ncap){
    char **nk = calloc(ncap, sizeof(char*));
    double *nv = malloc(ncap*sizeof(double));
    for(size_t i=0;i<m->cap;i++){
        if(!m->keys[i]) continue;
        uint64_t h = fnv1a(m->keys[i]);
        size_t j = hash_idx(h, ncap);
        while(nk[j]) j = (j+1)&(ncap-1);
        nk[j]=m->keys[i]; nv[j]=m->vals[i];
    }
    free(m->keys); free(m->vals);
    m->keys=nk; m->vals=nv; m->cap=ncap;
}
void dm_put(DblMap *m, const char *k, double v){ dm_put_owned(m, strdup(k), v); }
void dm_put_owned(DblMap *m, char *k, double v){
    if(m->cap==0) dm_resize(m, 64);
    if((m->count+1)*10 >= m->cap*7) dm_resize(m, m->cap*2);
    uint64_t h = fnv1a(k);
    size_t j = hash_idx(h, m->cap);
    while(m->keys[j]){
        if(strcmp(m->keys[j],k)==0){ m->vals[j]=v; free(k); return; }
        j = (j+1)&(m->cap-1);
    }
    m->keys[j]=k; m->vals[j]=v; m->count++;
}
int dm_get(const DblMap *m, const char *k, double *out){
    if(m->cap==0) return 0;
    uint64_t h = fnv1a(k);
    size_t j = hash_idx(h, m->cap);
    while(m->keys[j]){
        if(strcmp(m->keys[j],k)==0){ if(out)*out=m->vals[j]; return 1; }
        j = (j+1)&(m->cap-1);
    }
    return 0;
}
size_t dm_size(const DblMap *m){ return m->count; }
void dm_free(DblMap *m){
    for(size_t i=0;i<m->cap;i++) free(m->keys[i]);
    free(m->keys); free(m->vals); m->keys=NULL; m->vals=NULL; m->cap=m->count=0;
}
void dm_keys(DblMap *m, StrVec *out){
    for(size_t i=0;i<m->cap;i++) if(m->keys[i]) sv_push(out, m->keys[i]);
}

/* ---------------- GraphMap ---------------- */
void gm_init(GraphMap *g){ g->keys=NULL; g->adj=NULL; g->cap=0; g->count=0; }
static void gm_resize(GraphMap *g, size_t ncap){
    char **nk = calloc(ncap, sizeof(char*));
    StrVec *na = calloc(ncap, sizeof(StrVec));
    for(size_t i=0;i<g->cap;i++){
        if(!g->keys[i]) continue;
        uint64_t h = fnv1a(g->keys[i]);
        size_t j = hash_idx(h, ncap);
        while(nk[j]) j = (j+1)&(ncap-1);
        nk[j]=g->keys[i]; na[j]=g->adj[i];
    }
    free(g->keys); free(g->adj);
    g->keys=nk; g->adj=na; g->cap=ncap;
}
static StrVec *gm_find(GraphMap *g, const char *node){
    if(g->cap==0) return NULL;
    uint64_t h = fnv1a(node);
    size_t j = hash_idx(h, g->cap);
    while(g->keys[j]){
        if(strcmp(g->keys[j],node)==0) return &g->adj[j];
        j = (j+1)&(g->cap-1);
    }
    return NULL;
}
void gm_add_edge(GraphMap *g, const char *a, const char *b){
    if(g->cap==0) gm_resize(g, 64);
    uint64_t h = fnv1a(a);
    size_t j = hash_idx(h, g->cap);
    while(g->keys[j]){
        if(strcmp(g->keys[j],a)==0){
            if(!sv_contains(&g->adj[j], b)) sv_push(&g->adj[j], b);
            return;
        }
        j = (j+1)&(g->cap-1);
    }
    if((g->count+1)*10 >= g->cap*7) gm_resize(g, g->cap*2);
    h = fnv1a(a);
    j = hash_idx(h, g->cap);
    while(g->keys[j]) j = (j+1)&(g->cap-1);
    g->keys[j] = strdup(a);
    sv_init(&g->adj[j]);
    sv_push(&g->adj[j], b);
    g->count++;
}
StrVec *gm_adj(GraphMap *g, const char *node){ return gm_find(g, node); }
void gm_free(GraphMap *g){
    for(size_t i=0;i<g->cap;i++){ free(g->keys[i]); sv_free(&g->adj[i]); }
    free(g->keys); free(g->adj); g->keys=NULL; g->adj=NULL; g->cap=g->count=0;
}
void gm_nodes(GraphMap *g, StrVec *out){
    for(size_t i=0;i<g->cap;i++) if(g->keys[i]) sv_push(out, g->keys[i]);
}

/* ---------------- Java-String helpers ---------------- */
char *substring(const char *s, int begin, int end){
    int len = (int)strlen(s);
    if(begin < 0) begin = 0;
    if(end < 0 || end > len) end = len;
    if(begin > end) begin = end;
    size_t n = (size_t)(end - begin);
    char *r = malloc(n+1);
    memcpy(r, s+begin, n); r[n]='\0';
    return r;
}
int index_of(const char *s, const char *needle, int from){
    if(from < 0) from = 0;
    const char *p = strstr(s + from, needle);
    return p ? (int)(p - s) : -1;
}
int last_index_of(const char *s, const char *needle, int from){
    int len = (int)strlen(s);
    if(from < 0 || from > len) from = len;
    size_t n = strlen(needle);
    if(n == 0) return from;
    for(int i = from - (int)n; i >= 0; i--){
        if(strncmp(s+i, needle, n)==0) return i;
    }
    return -1;
}
int str_contains(const char *s, const char *needle){ return strstr(s, needle)!=NULL; }
int str_starts_with(const char *s, const char *p){ return strncmp(s,p,strlen(p))==0; }
int str_ends_with(const char *s, const char *p){
    size_t ls=strlen(s), lp=strlen(p);
    return ls>=lp && strcmp(s+ls-lp, p)==0;
}
char *trim_copy(const char *s){
    const char *a=s, *b=s+strlen(s);
    while(a<b && (*a==' '||*a=='\t'||*a=='\r'||*a=='\n')) a++;
    while(b>a && (b[-1]==' '||b[-1]=='\t'||b[-1]=='\r'||b[-1]=='\n')) b--;
    size_t n=(size_t)(b-a);
    char *r=malloc(n+1); memcpy(r,a,n); r[n]='\0';
    return r;
}
void trim_inplace(char *s){
    char *a=s, *b=s+strlen(s);
    while(a<b && (*a==' '||*a=='\t'||*a=='\r'||*a=='\n')) a++;
    while(b>a && (b[-1]==' '||b[-1]=='\t'||b[-1]=='\r'||b[-1]=='\n')) b--;
    memmove(s,a,(size_t)(b-a)); s[b-a]='\0';
}
char *replace_char(const char *s, char from, char to){
    char *r = strdup(s);
    for(char *p=r; *p; p++) if(*p==from) *p=to;
    return r;
}
/* Java split("\t"): split on tab; Java drops trailing empty strings (limit 0).
 * Our data has no trailing tabs, so keep all parts; caller trims fields. */
char **split_tab(const char *s, int *out_n){
    int count = 0;
    for(const char *p=s;;){
        const char *q = strchr(p, '\t');
        count++;
        if(!q) break;
        p = q+1;
    }
    char **arr = malloc((size_t)(count?count:1)*sizeof(char*));
    int i=0;
    const char *p=s;
    while(1){
        const char *q = strchr(p, '\t');
        if(!q){ arr[i++]=strdup(p); break; }
        size_t n=(size_t)(q-p);
        arr[i]=malloc(n+1); memcpy(arr[i],p,n); arr[i][n]='\0';
        i++;
        p=q+1;
    }
    *out_n = count;
    return arr;
}

/* ---------------- number formatting ---------------- */
double round2(double x){ return round(x*100.0)/100.0; }

/* Java Double.toString style: shortest decimal that round-trips,
 * integral values printed as "N.0" (e.g. 658 -> "658.0", 12.34 -> "12.34"). */
void double_to_string(double x, char *out, size_t outsz){
    if(isnan(x)){ snprintf(out,outsz,"NaN"); return; }
    if(isinf(x)){ snprintf(out,outsz, x>0?"Infinity":"-Infinity"); return; }
    char buf[64];
    /* shortest fixed-point precision that round-trips */
    int prec = -1;
    for(int p=0;p<=17;p++){
        snprintf(buf, sizeof(buf), "%.*f", p, x);
        if(strtod(buf,NULL)==x){ prec=p; break; }
    }
    if(prec < 0) prec = 17;
    /* strip trailing zeros but keep at least one digit after '.' */
    char *dot = strchr(buf,'.');
    if(dot){
        char *end = buf + strlen(buf) - 1;
        while(end > dot && *end=='0'){ *end='\0'; end--; }
        if(*(dot+1)=='\0') strcat(buf, "0");   /* "N." -> "N.0" */
    } else {
        strcat(buf, ".0");
    }
    snprintf(out, outsz, "%s", buf);
}
