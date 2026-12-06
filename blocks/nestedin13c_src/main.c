/* main.c — CLI + orchestration. Drop-in replacement for `java -jar nestedIn13.jar`.
 * CLI and output naming mirror NestedIn.java exactly. */
#include "phylo.h"
#include <dirent.h>
#include <math.h>
#include <pthread.h>
#include <stdarg.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <sys/file.h>
#include <sys/stat.h>
#include <time.h>
#include <unistd.h>

static const char *VERSION = "nestedin13c 3.0.0-native-root-direction";

/* ---------------- config ---------------- */
typedef struct {
    RootOptions root;
    char *indir;
    char *donor;
    double cut;
    char *optionals;
    char *ignored;
    char *outHGT; /* -out value or "" */
    int getInGroup;
    int minStrongNode;
    int minAllNode;
    int minOutGroupSize;
    int thread;
    char *dirOfDatabase;
    int minNumberOfReceptor;
    int minNumberOfDonor;
} Config;

static void cfg_init(Config *c) {
    c->root = (RootOptions){"mad", NULL, 0.05};
    c->indir = NULL;
    c->donor = NULL;
    c->cut = 0.0;
    c->optionals = strdup("");
    c->ignored = strdup("");
    c->outHGT = strdup("");
    c->getInGroup = 0;
    c->minStrongNode = 2;
    c->minAllNode = 2;
    c->minOutGroupSize = 3;
    c->thread = 1;
    c->dirOfDatabase = NULL;
    c->minNumberOfReceptor = 2;
    c->minNumberOfDonor = 2;
}
static void cfg_free(Config *c) {
    free(c->indir);
    free(c->donor);
    free(c->optionals);
    free(c->ignored);
    free(c->outHGT);
    free(c->dirOfDatabase);
}

/* ---------------- arg parsing (Apache Commons CLI compatible) ---------------- */
typedef struct {
    const char *shortname;
    const char *longname;
    int has_arg;
} OptSpec;

static const OptSpec OPTS[] = {
    {"root-method", "root-method", 1},
    {"root-outgroup", "root-outgroup", 1},
    {"root-window", "root-window", 1},
    {"h", "help", 0},
    {"v", "version", 0},
    {"dir", "directory", 1},
    {"don", "donor", 1},
    {"cut", "cutoff", 1},
    {"out", "output", 1},
    {"opt", "optional", 1},
    {"ign", "ignore", 1},
    {"igp", "ingroup", 0},
    {"ssn", "ssnode", 1},
    {"asn", "asnode", 1},
    {"ogs", "outgroupsize", 1},
    {"thd", "thread", 1},
    {"dbpath", "dirOfDatabase", 1},
    {"mrn", "minimalReceptorNumber", 1},
    {"mdn", "minimalDonorNumber", 1},
};
#define NOPTS (sizeof(OPTS) / sizeof(OPTS[0]))

/* returns index into OPTS for an option name, or -1 */
static int match_opt(const char *name) {
    for (size_t i = 0; i < NOPTS; i++) {
        if (strcmp(name, OPTS[i].shortname) == 0 || strcmp(name, OPTS[i].longname) == 0)
            return (int)i;
    }
    return -1;
}

static void print_usage(void) {
    printf("usage: nestedin13c -dir myDirectory -don myDonor -dbpath myPathOfDatabase ...\n");
    printf(" --root-method <mad|outgroup|none> (default mad)\n --root-outgroup <file> exact leaf "
           "labels, one per line\n --root-window <fraction> relative MAD sensitivity window "
           "(default .05; not a confidence interval)\n");
    printf(" -dir,--directory <arg>         input Directory containing newick trees\n");
    printf(" -don,--donor <arg>             Donor(s); separate multiple donors with comma\n");
    printf(" -cut,--cutoff <arg>            node support Cutoff (default=0)\n");
    printf(" -out,--output <arg>            specify suffix for Output directory and files\n");
    printf(" -opt,--optional <arg>          Optional taxa allowed in monophyletic ingroup\n");
    printf(" -ign,--ignore <arg>            taxa to be Ignored while screening trees\n");
    printf(" -igp,--ingroup                 export details of monophyletic Ingroups\n");
    printf(" -ssn,--ssnode <arg>            minimal Strongly Supported Nodes (default=2)\n");
    printf(" -asn,--asnode <arg>            minimal number of All Supporting Nodes (default=2)\n");
    printf(" -ogs,--outgroupsize <arg>      minimal OutGroup Size (default=3)\n");
    printf(" -thd,--thread <arg>            number of threads to use (default=1)\n");
    printf(" -dbpath,--dirOfDatabase <arg>  directory of database\n");
    printf(" -mrn,--minimalReceptorNumber <arg>  minimal number of receptor (default=2)\n");
    printf(" -mdn,--minimalDonorNumber <arg>     minimal number of donor (default=2)\n");
}

static int parse_args(int argc, char **argv, Config *c) {
    if (argc == 0) {
        print_usage();
        return -1;
    }
    for (int i = 0; i < argc; i++) {
        const char *a = argv[i];
        if (a[0] != '-') {
            continue;
        } /* ignore bare positional (Java would error; rare) */
        const char *body = a + 1;
        if (body[0] == '-')
            body++;
        /* split on '=' */
        char namebuf[256];
        snprintf(namebuf, sizeof(namebuf), "%s", body);
        const char *val = NULL;
        char *eq = strchr(namebuf, '=');
        if (eq) {
            *eq = '\0';
            val = eq + 1;
        }
        int oi = match_opt(namebuf);
        if (oi < 0) {
            fprintf(stderr, "Unrecognized option: %s\n", a);
            print_usage();
            return 1;
        }
        if (strcmp(namebuf, "h") == 0 || strcmp(namebuf, "help") == 0) {
            print_usage();
            return -1;
        }
        if (strcmp(namebuf, "v") == 0 || strcmp(namebuf, "version") == 0) {
            printf("%s\n", VERSION);
            return -1;
        }
        if (OPTS[oi].has_arg) {
            if (!val) {
                if (i + 1 < argc)
                    val = argv[++i];
                else {
                    fprintf(stderr, "Missing argument for %s\n", a);
                    return 1;
                }
            }
        }
        const char *o = namebuf;
        if (!strcmp(o, "root-method")) {
            c->root.method = val;
        } else if (!strcmp(o, "root-outgroup")) {
            c->root.outgroup = val;
        } else if (!strcmp(o, "root-window")) {
            c->root.window = atof(val);
        } else if (strcmp(o, "dir") == 0 || strcmp(o, "directory") == 0) {
            free(c->indir);
            c->indir = strdup(val);
        } else if (strcmp(o, "don") == 0 || strcmp(o, "donor") == 0) {
            free(c->donor);
            c->donor = strdup(val);
        } else if (strcmp(o, "cut") == 0 || strcmp(o, "cutoff") == 0) {
            c->cut = atof(val);
        } else if (strcmp(o, "out") == 0 || strcmp(o, "output") == 0) {
            free(c->outHGT);
            c->outHGT = strdup(val);
        } else if (strcmp(o, "opt") == 0 || strcmp(o, "optional") == 0) {
            free(c->optionals);
            c->optionals = strdup(val);
        } else if (strcmp(o, "ign") == 0 || strcmp(o, "ignore") == 0) {
            free(c->ignored);
            c->ignored = strdup(val);
        } else if (strcmp(o, "igp") == 0 || strcmp(o, "ingroup") == 0) {
            c->getInGroup = 1;
        } else if (strcmp(o, "ssn") == 0 || strcmp(o, "ssnode") == 0) {
            c->minStrongNode = atoi(val);
        } else if (strcmp(o, "asn") == 0 || strcmp(o, "asnode") == 0) {
            c->minAllNode = atoi(val);
        } else if (strcmp(o, "ogs") == 0 || strcmp(o, "outgroupsize") == 0) {
            c->minOutGroupSize = atoi(val);
        } else if (strcmp(o, "thd") == 0 || strcmp(o, "thread") == 0) {
            c->thread = atoi(val);
        } else if (strcmp(o, "dbpath") == 0 || strcmp(o, "dirOfDatabase") == 0) {
            free(c->dirOfDatabase);
            c->dirOfDatabase = strdup(val);
        } else if (strcmp(o, "mrn") == 0 || strcmp(o, "minimalReceptorNumber") == 0) {
            c->minNumberOfReceptor = atoi(val);
        } else if (strcmp(o, "mdn") == 0 || strcmp(o, "minimalDonorNumber") == 0) {
            c->minNumberOfDonor = atoi(val);
        }
    }
    if ((strcmp(c->root.method, "mad") && strcmp(c->root.method, "none") &&
         strcmp(c->root.method, "outgroup")) ||
        !isfinite(c->root.window) || c->root.window < 0 || c->root.window > 1) {
        fprintf(stderr, "Invalid rooting options\n");
        return 1;
    }
    if (!strcmp(c->root.method, "outgroup") && !c->root.outgroup) {
        fprintf(stderr, "--root-outgroup is required\n");
        return 1;
    }
    return 0;
}

/* ---------------- helpers ---------------- */
static int is_regular(const char *p) {
    struct stat st;
    return stat(p, &st) == 0 && S_ISREG(st.st_mode);
}

static int is_tree_file(const char *name) {
    return str_ends_with(name, "tree") || str_ends_with(name, "tre") ||
           str_ends_with(name, "treefile");
}

/* Only remove suffixes: accession dots are part of the query identifier. */
static char *get_query(const char *input) {
    const char *base = strrchr(input, '/');
    base = base ? base + 1 : input;
    const char *suffixes[] = {".treefile", ".tree", ".tre"};
    for (size_t i = 0; i < sizeof(suffixes) / sizeof(*suffixes); i++) {
        if (str_ends_with(base, suffixes[i])) {
            char *q = substring(base, 0, (int)(strlen(base) - strlen(suffixes[i])));
            char *tag = strstr(q, "_2refseq");
            if (tag)
                *tag = 0;
            tag = strstr(q, ".contre");
            if (tag)
                *tag = 0;
            return q;
        }
    }
    return NULL;
}

/* ---------------- thread worker ---------------- */
typedef struct {
    StrVec *files;
    const char **assessability;
    Taxonomy *tax;
    const Config *cfg;
    char *dirOfBLAST;
    char *outDir;
    /* shared */
    StrVec *results; /* outcome lines (shared, completion order) */
    pthread_mutex_t *res_lock;
    int *next_index;
    pthread_mutex_t *idx_lock;
    /* per-thread */
    int failures;
    StrVec direction_lines;
    StrVec hgt_lines; /* per-task info lines */
} Worker;

static void *worker_run(void *arg) {
    Worker *w = arg;
    while (1) {
        pthread_mutex_lock(w->idx_lock);
        int index = (*w->next_index)++;
        pthread_mutex_unlock(w->idx_lock);
        if (index >= (int)w->files->len)
            break;

        const char *f = w->files->items[index];
        char *query = get_query(f);
        if (!query || !query[0]) {
            w->failures++;
            w->assessability[index] = "ERROR_INVALID_QUERY";
            free(query);
            continue;
        }

        const char *full = sm_get(&w->tax->abbreviation_name, query);
        if (full) {
            free(query);
            query = strdup(full);
        }
        TreeResult tr;
        hgt_result_init(&tr);
        hgt_process_tree(f, query, w->tax, w->cfg->donor, w->cfg->cut, w->cfg->optionals,
                         w->cfg->ignored, w->cfg->minStrongNode, w->cfg->minAllNode,
                         w->cfg->minOutGroupSize, w->cfg->minNumberOfReceptor,
                         w->cfg->minNumberOfDonor, w->dirOfBLAST, &w->cfg->root, &tr);
        w->failures += tr.error;
        w->assessability[index] = tr.error ? "ERROR_TREE_OR_QUERY"
            : tr.single_tip ? "UNASSESSABLE_SINGLE_TIP" : "PROCESSED";
        if (tr.outcome) {
            pthread_mutex_lock(w->res_lock);
            sv_push(w->results, tr.outcome);
            pthread_mutex_unlock(w->res_lock);
        }
        /* collect info lines (per-thread) */
        for (size_t i = 0; i < tr.hgt_lines.len; i++)
            sv_push(&w->hgt_lines, tr.hgt_lines.items[i]);
        for (size_t i = 0; i < tr.direction_lines.len; i++)
            sv_push(&w->direction_lines, tr.direction_lines.items[i]);
        if (tr.outcome) {
            StrBuf path;
            sb_init(&path);
            sb_append(&path, w->outDir);
            sb_append_ch(&path, '/');
            sb_append(&path, query);
            sb_append(&path, ".treefile");
            FILE *src = fopen(f, "r"), *dst = fopen(path.data, "w");
            if (src && dst) {
                char buf[8192];
                size_t n;
                while ((n = fread(buf, 1, sizeof(buf), src)))
                    fwrite(buf, 1, n, dst);
            }
            if (src)
                fclose(src);
            if (dst)
                fclose(dst);
            sb_free(&path);
            sb_init(&path);
            sb_append(&path, w->outDir);
            sb_append_ch(&path, '/');
            sb_append(&path, query);
            sb_append(&path, ".rooted.nwk");
            if (tr.rooted_tree && *tr.rooted_tree) {
                FILE *rf = fopen(path.data, "w");
                if (rf) {
                    fprintf(rf, "%s\n", tr.rooted_tree);
                    fclose(rf);
                }
            }
            sb_free(&path);
            sb_init(&path);
            sb_append(&path, w->outDir);
            sb_append_ch(&path, '/');
            sb_append(&path, query);
            sb_append(&path, ".roots.nwk");
            if (tr.root_alternatives) {
                FILE *rf = fopen(path.data, "w");
                if (rf) {
                    fputs(tr.root_alternatives, rf);
                    fclose(rf);
                }
            }
            sb_free(&path);
        }
        hgt_result_free(&tr);
        free(query);
    }
    return NULL;
}

/* ---------------- main ---------------- */
int main(int argc, char **argv) {
    Config cfg;
    cfg_init(&cfg);
    int pr = parse_args(argc - 1, argv + 1, &cfg);
    if (pr != 0) {
        cfg_free(&cfg);
        return pr < 0 ? 0 : pr;
    }

    if (!cfg.indir || !cfg.indir[0]) {
        fprintf(stderr, "Warning: no input directory is specified\n");
        cfg_free(&cfg);
        return 1;
    }
    if (!cfg.donor || !cfg.donor[0]) {
        fprintf(stderr, "Warning: no donor(s) is specified\n");
        cfg_free(&cfg);
        return 1;
    }

    /* derive paths (Java parseArgumentInputs) */
    char *indir_trim = trim_copy(cfg.indir);
    int lastslash = last_index_of(indir_trim, "/", -1);
    char *dirOfFiledir = substring(indir_trim, 0, lastslash);
    StrBuf dbf_seq;
    sb_init(&dbf_seq);
    sb_append(&dbf_seq, dirOfFiledir);
    sb_append(&dbf_seq, "/Database_sequences_id.txt");
    StrBuf qry_seq;
    sb_init(&qry_seq);
    sb_append(&qry_seq, dirOfFiledir);
    sb_append(&qry_seq, "/Query_sequences_id.txt");
    StrBuf blast_dir;
    sb_init(&blast_dir);
    sb_append(&blast_dir, dirOfFiledir);
    sb_append(&blast_dir, "/filesdir");

    /* load taxonomy */
    Taxonomy tax;
    tax_init(&tax);
    if (cfg.dirOfDatabase) {
        StrBuf p;
        sb_init(&p);
        sb_append(&p, cfg.dirOfDatabase);
        sb_append(&p, "/taxonomy/nodes.dmp");
        tax_load_nodes(&tax, p.data);
        sb_free(&p);
        sb_init(&p);
        sb_append(&p, cfg.dirOfDatabase);
        sb_append(&p, "/TimeLine.txt");
        tax_load_timeline(&tax, p.data);
        sb_free(&p);
        sb_init(&p);
        sb_append(&p, cfg.dirOfDatabase);
        sb_append(&p, "/taxonomy/names.dmp");
        tax_load_names(&tax, p.data);
        sb_free(&p);
        sb_init(&p);
        sb_append(&p, cfg.dirOfDatabase);
        sb_append(&p, "/taxonomy/merged.dmp");
        tax_load_merged(&tax, p.data);
        sb_free(&p);
    }
    tax_load_seqids(&tax, dbf_seq.data);
    tax_load_seqids(&tax, qry_seq.data);

    /* setOutputFileAandDirectory */
    char *outHGT = NULL, *outDir = NULL;
    if (cfg.outHGT[0]) {
        outHGT = strdup(cfg.outHGT);
    } else {
        StrBuf o;
        sb_init(&o);
        sb_append(&o, indir_trim);
        /* strip trailing "/" */
        if (o.len > 0 && o.data[o.len - 1] == '/')
            o.data[--o.len] = '\0';
        sb_append(&o, ".From");
        sb_append(&o, cfg.donor);
        sb_append(&o, "_Cut");
        char cs[64];
        double_to_string(cfg.cut, cs, sizeof(cs));
        sb_append(&o, cs);
        if (cfg.optionals[0]) {
            sb_append(&o, "_With");
            sb_append(&o, cfg.optionals);
        }
        if (cfg.ignored[0]) {
            sb_append(&o, "_Ign");
            sb_append(&o, cfg.ignored);
        }
        if (cfg.minStrongNode > 1) {
            char b[32];
            snprintf(b, sizeof(b), "_Ssn%d", cfg.minStrongNode);
            sb_append(&o, b);
            if (cfg.minAllNode > 2) {
                snprintf(b, sizeof(b), "Asn%d", cfg.minAllNode);
                sb_append(&o, b);
            }
        } else if (cfg.minAllNode > 2) {
            char b[32];
            snprintf(b, sizeof(b), "_Asn%d", cfg.minAllNode);
            sb_append(&o, b);
        }
        if (cfg.minOutGroupSize > 0) {
            char b[32];
            snprintf(b, sizeof(b), "_OutGrpSz%d", cfg.minOutGroupSize);
            sb_append(&o, b);
        }
        if (cfg.minNumberOfReceptor > 2) {
            char b[32];
            snprintf(b, sizeof(b), "_MinReceptor%d", cfg.minNumberOfReceptor);
            sb_append(&o, b);
        }
        if (cfg.minNumberOfDonor > 2) {
            char b[32];
            snprintf(b, sizeof(b), "_MinDonor%d", cfg.minNumberOfDonor);
            sb_append(&o, b);
        }
        /* replaceAll("," , "") */
        StrBuf o2;
        sb_init(&o2);
        for (size_t i = 0; i < o.len; i++)
            if (o.data[i] != ',')
                sb_append_ch(&o2, o.data[i]);
        outHGT = sb_detach(&o2);
        sb_free(&o);
    }
    StrBuf od;
    sb_init(&od);
    sb_append(&od, outHGT);
    sb_append(&od, ".trees");
    outDir = sb_detach(&od);
    mkdir(outDir, 0755);

    StrBuf oc;
    sb_init(&oc);
    sb_append(&oc, outHGT);
    sb_append(&oc, ".candidates.txt");
    char *cand_file = sb_detach(&oc);

    /* prints (Java System.out) */
    char cutbuf[64];
    double_to_string(cfg.cut, cutbuf, sizeof(cutbuf));
    printf("direcotry: %s\n", indir_trim);
    printf("donor(s): %s\n", cfg.donor);
    printf("branch support cutoff: %s\n", cutbuf);
    if (cfg.optionals[0])
        printf("optional taxa: %s\n", cfg.optionals);
    if (cfg.ignored[0])
        printf("ignored taxa:  %s\n", cfg.ignored);
    if (cfg.minStrongNode > 1)
        printf("strong node number cutoff: %d\n", cfg.minStrongNode);
    if (cfg.minAllNode > 2)
        printf("all node number cutoff   : %d\n", cfg.minAllNode);
    if (cfg.minOutGroupSize != 0)
        printf("outgroup size cutoff: %d\n", cfg.minOutGroupSize);

    /* collect tree files */
    StrVec files;
    sv_init(&files);
    DIR *d = opendir(indir_trim);
    if (d) {
        struct dirent *de;
        while ((de = readdir(d))) {
            if (de->d_name[0] == '.')
                continue;
            if (!is_tree_file(de->d_name))
                continue;
            StrBuf fp;
            sb_init(&fp);
            sb_append(&fp, indir_trim);
            sb_append_ch(&fp, '/');
            sb_append(&fp, de->d_name);
            if (is_regular(fp.data))
                sv_push_owned(&files, sb_detach(&fp));
            else
                sb_free(&fp);
        }
        closedir(d);
    }

    long long start_ms = (long long)(clock() * 1000LL / CLOCKS_PER_SEC);

    /* process */
    StrVec results;
    sv_init(&results);
    pthread_mutex_t res_lock = PTHREAD_MUTEX_INITIALIZER;
    pthread_mutex_t idx_lock = PTHREAD_MUTEX_INITIALIZER;
    int next_index = 0;
    int nthread = cfg.thread > 0 ? cfg.thread : 1;

    const char **assessability = calloc(files.len ? files.len : 1, sizeof(*assessability));
    if (!assessability) return 1;
    Worker *workers = calloc(nthread, sizeof(Worker));
    pthread_t *tids = calloc(nthread, sizeof(pthread_t));
    for (int i = 0; i < nthread; i++) {
        workers[i].files = &files;
        workers[i].assessability = assessability;
        workers[i].tax = &tax;
        workers[i].cfg = &cfg;
        workers[i].dirOfBLAST = blast_dir.data;
        workers[i].outDir = outDir;
        workers[i].results = &results;
        workers[i].res_lock = &res_lock;
        workers[i].next_index = &next_index;
        workers[i].idx_lock = &idx_lock;
        sv_init(&workers[i].hgt_lines);
        sv_init(&workers[i].direction_lines);
        pthread_create(&tids[i], NULL, worker_run, &workers[i]);
    }
    int failures = 0;
    StrVec all_directions;
    sv_init(&all_directions);
    StrVec all_hgt_lines;
    sv_init(&all_hgt_lines);
    for (int i = 0; i < nthread; i++) {
        pthread_join(tids[i], NULL);
        failures += workers[i].failures;
        for (size_t j = 0; j < workers[i].hgt_lines.len; j++)
            sv_push(&all_hgt_lines, workers[i].hgt_lines.items[j]);
        sv_free(&workers[i].hgt_lines);
        for (size_t j = 0; j < workers[i].direction_lines.len; j++)
            sv_push(&all_directions, workers[i].direction_lines.items[j]);
        sv_free(&workers[i].direction_lines);
    }

    /* A separate atomic receipt for each native donor invocation retains every input. */
    StrBuf receipt, temp;
    sb_init(&receipt);
    sb_append(&receipt, outHGT);
    sb_append(&receipt, ".assessability.tsv");
    sb_init(&temp);
    sb_append(&temp, receipt.data);
    sb_append(&temp, ".XXXXXX");
    int fd = mkstemp(temp.data);
    FILE *audit = fd < 0 ? NULL : fdopen(fd, "w");
    int audit_ok = audit != NULL;
    if (audit) {
        if (fprintf(audit, "TreeFile\tDonor\tAssessment\n") < 0) audit_ok = 0;
        for (size_t i = 0; i < files.len; ++i) {
            if (!assessability[i] || strpbrk(files.items[i], "\t\r\n") ||
                strpbrk(cfg.donor, "\t\r\n") ||
                fprintf(audit, "%s\t%s\t%s\n", files.items[i], cfg.donor, assessability[i]) < 0)
                audit_ok = 0;
        }
        if (fclose(audit) != 0) audit_ok = 0;
    } else if (fd >= 0) close(fd);
    if (!audit_ok || rename(temp.data, receipt.data) != 0) {
        fprintf(stderr, "[ERROR] could not publish complete tree assessment receipt: %s\n", receipt.data);
        failures++;
        if (fd >= 0) unlink(temp.data);
    }
    free(assessability);
    sb_free(&temp);
    sb_free(&receipt);

    /* write candidates */
    FILE *cf = fopen(cand_file, "w");
    if (cf) {
        char cs[64];
        double_to_string(cfg.cut, cs, sizeof(cs));
        fprintf(cf, "Gene\tNum.Node(support>=%s)\tNum.Node(support<%s)\tTotal\n", cs, cs);
        for (size_t i = 0; i < results.len; i++)
            fprintf(cf, "%s\n", results.items[i]);
        fclose(cf);
    } else {
        fprintf(stderr, "#-> errorous writting to file: %s\n", cand_file);
    }

    /* write HGT_<workdir>.info.txt (append mode) */
    /* Match inferHGT.hgt_stem: remove only recognized directory suffixes. */
    const char *base_name = strrchr(dirOfFiledir, '/');
    base_name = base_name ? base_name + 1 : dirOfFiledir;
    char *workdir = strdup(base_name);
    const char *suffixes[] = {"_dir", "_thin", "_middle", "_fat"};
    size_t stem_len = strlen(workdir);
    for (size_t i = 0; i < sizeof(suffixes) / sizeof(suffixes[0]); i++) {
        size_t suffix_len = strlen(suffixes[i]);
        if (stem_len >= suffix_len &&
            strcmp(workdir + stem_len - suffix_len, suffixes[i]) == 0) {
            workdir[stem_len - suffix_len] = '\0';
            break;
        }
    }
    StrBuf info_path;
    sb_init(&info_path);
    sb_append(&info_path, dirOfFiledir);
    sb_append(&info_path, "/HGT_");
    sb_append(&info_path, workdir);
    sb_append(&info_path, ".info.txt");
    /* check if file exists and empty */
    int is_empty = 1;
    FILE *chk = fopen(info_path.data, "r");
    if (chk) {
        char c;
        if (fread(&c, 1, 1, chk) == 1)
            is_empty = 0;
        fclose(chk);
    }
    FILE *ifp = fopen(info_path.data, "a");
    if (ifp) {
        flock(fileno(ifp), LOCK_EX);
        struct stat st;
        fstat(fileno(ifp), &st);
        is_empty = st.st_size == 0;
        if (is_empty)
            fprintf(ifp, "#GeneName\trole\tDonorNode\tDNtime\tReceptorNode\tRNtime\tMMSH_OUT\tMMSH_"
                         "IN\tAI(CHE)\thU(CHS)\thBL(CHBL)\tNodeLevel\n");
        for (size_t i = 0; i < all_hgt_lines.len; i++)
            fprintf(ifp, "%s\n", all_hgt_lines.items[i]);
        fflush(ifp);
    } else {
        fprintf(stderr, "#-> errorous writting to file: HGT_%s.info.txt\n", workdir);
    }

    StrBuf dp;
    sb_init(&dp);
    sb_append(&dp, info_path.data);
    sb_append(&dp, ".native.tsv");
    FILE *df = fopen(dp.data, is_empty ? "w+" : "a+");
    if (df) {
        fseek(df, 0, SEEK_END);
        if (ftell(df) == 0)
            fprintf(
                df,
                "#GeneName\trole\tDonorNode\tDNtime\tReceptorNode\tRNtime\tMMSH_OUT\tMMSH_IN\tAI("
                "CHE)\thU(CHS)\thBL(CHBL)"
                "\tNodeLevel\tDirectionMethod\tDirectionStatus\tDirectionReason\tQueryNode\tPartner"
                "Node\tDonorTaxid\tReceptorTaxid\tDirectionScore\tDirectionPvalue\tRootScenarios\tI"
                "nformativeRoots\tReceptorVotes\tDonorVotes\tRootStatus\tRootMAD\tRootWindow\tDirec"
                "tionPreference\tRootVoteDetails\tDirectionCutoff\tOriginalLeafCount\tDonorPhylum\tQueryMembersJSON\tPartnerMembersJSON"
                "\n");
        for (size_t i = 0; i < all_directions.len; i++)
            fprintf(df, "%s\n", all_directions.items[i]);
        fclose(df);
    } else
        fprintf(stderr, "Cannot write native direction evidence\n");
    if (ifp) {
        flock(fileno(ifp), LOCK_UN);
        fclose(ifp);
    }
    sb_free(&dp);
    sv_free(&all_directions);
    long long end_ms = (long long)(clock() * 1000LL / CLOCKS_PER_SEC);
    printf("take %lld seconds.\n", (end_ms - start_ms) / 1000);
    printf("%zu trees meet user criteria.\n", results.len);

    /* cleanup */
    free(workdir);
    sb_free(&info_path);
    sv_free(&all_hgt_lines);
    sv_free(&results);
    free(workers);
    free(tids);
    sv_free(&files);
    free(cand_file);
    free(outDir);
    free(outHGT);
    free(dirOfFiledir);
    free(indir_trim);
    sb_free(&dbf_seq);
    sb_free(&qry_seq);
    sb_free(&blast_dir);
    tax_free(&tax);
    cfg_free(&cfg);
    if (failures)
        fprintf(stderr, "[ERROR] %d tree(s) could not be processed\n", failures);
    return failures ? 1 : 0;
}
