#include "common.h"
#include "backend_lmdb.h"
#include <getopt.h>
#include <sys/stat.h>
#include <errno.h>

static void usage(void) {
    fputs(
        "Usage: isamtools update [options] <isam-or-store>\n"
        "\n"
        "Mutate metadata of a store .ssam or alignment-view .isam.\n"
        "\n"
        "Options:\n"
        "  --name NAME            Set logical alias.\n"
        "  --store-path PATH      Set canonical store path (alignment view).\n"
        "  --store-index-path P   Set canonical store-index path (alignment view).\n"
        "  --reference-name NAME  Set reference name (store).\n"
        "  --reference-fasta P    Set reference FASTA path (store).\n"
        "  --set KEY=VALUE        Set arbitrary meta key.\n"
        "  --set-file KEY=FILE    Set meta key to the exact contents of FILE\n"
        "                         ('-' reads stdin; trailing newlines are kept).\n"
        "  --unset KEY            Remove meta key.\n"
        "  -h, --help             Show this help.\n",
        stderr);
}

/* The whole file as a NUL-terminated string; meta values are C strings, so a
 * NUL byte inside the file would silently truncate the value. */
static char *read_value_file(const char *path) {
    FILE *fp = strcmp(path, "-") == 0 ? stdin : fopen(path, "rb");
    if (!fp) die("--set-file: cannot open '%s': %s", path, strerror(errno));
    size_t len = 0, cap = 4096;
    char *buf = xmalloc(cap);
    for (;;) {
        if (len + 1 >= cap) { cap *= 2; buf = xrealloc(buf, cap); }
        size_t n = fread(buf + len, 1, cap - 1 - len, fp);
        len += n;
        if (n == 0) break;
    }
    if (ferror(fp)) die("--set-file: error reading '%s'", path);
    if (fp != stdin) fclose(fp);
    if (memchr(buf, '\0', len))
        die("--set-file: '%s' contains a NUL byte; meta values are text", path);
    buf[len] = '\0';
    return buf;
}

static char *resolve_isam_path(const char *p) {
    if (isam_is_view_index_path(p) || isam_is_store_index_path(p))
        return xstrdup(p);
    return isam_store_index_path_for(p);
}

int cmd_update(int argc, char **argv) {
    /* collect operations */
    typedef struct { const char *key; const char *value; int unset; } op_t;
    op_t *ops = NULL;
    size_t n_ops = 0, cap = 0;
    #define ADD_OP(k, v, u) do { \
        if (n_ops == cap) { cap = cap ? cap * 2 : 8; ops = xrealloc(ops, cap * sizeof *ops); } \
        ops[n_ops].key = (k); ops[n_ops].value = (v); ops[n_ops].unset = (u); ++n_ops; \
    } while (0)

    static struct option longopts[] = {
        {"name",              required_argument, 0, 1000},
        {"store-path",        required_argument, 0, 1001},
        {"store-index-path",  required_argument, 0, 1002},
        {"reference-name",    required_argument, 0, 1003},
        {"reference-fasta",   required_argument, 0, 1004},
        {"set",               required_argument, 0, 1005},
        {"unset",             required_argument, 0, 1006},
        {"set-file",          required_argument, 0, 1007},
        {"help",              no_argument,       0, 'h'},
        {0,0,0,0}
    };
    int c;
    optind = 1;
    while ((c = getopt_long(argc, argv, "h", longopts, NULL)) != -1) {
        switch (c) {
        case 1000: ADD_OP("name",              optarg, 0); break;
        case 1001: ADD_OP("store_path",        optarg, 0); break;
        case 1002: ADD_OP("store_index_path",  optarg, 0); break;
        case 1003: ADD_OP("reference_name",    optarg, 0); break;
        case 1004: ADD_OP("reference_fasta",   optarg, 0); break;
        case 1005: {
            char *eq = strchr(optarg, '=');
            if (!eq) die("--set requires KEY=VALUE");
            *eq = 0;
            ADD_OP(xstrdup(optarg), xstrdup(eq + 1), 0);
            break;
        }
        case 1006: ADD_OP(optarg, NULL, 1); break;
        case 1007: {
            char *eq = strchr(optarg, '=');
            if (!eq || eq == optarg || !eq[1]) die("--set-file requires KEY=FILE");
            *eq = 0;
            ADD_OP(xstrdup(optarg), read_value_file(eq + 1), 0);
            break;
        }
        case 'h':  usage(); free(ops); return 0;
        default:   usage(); free(ops); return 2;
        }
    }
    if (optind >= argc) { usage(); free(ops); return 2; }
    if (n_ops == 0) die("no update operations specified");

    char *isam_path = resolve_isam_path(argv[optind]);

    struct stat st;
    if (stat(isam_path, &st) != 0)
        die("stat '%s': %s", isam_path, strerror(errno));
    if (S_ISDIR(st.st_mode))
        die("'%s' is a directory; LMDB index files are file-backed", isam_path);
    lmdb_backend_t *lmdb = lmdb_backend_open(isam_path, /*readonly*/0, 0);
    lmdb_backend_begin(lmdb);
    for (size_t i = 0; i < n_ops; ++i) {
        if (ops[i].unset) lmdb_view_delete_meta(lmdb, ops[i].key);
        else              lmdb_backend_meta_set(lmdb, ops[i].key, ops[i].value);
    }
    lmdb_backend_commit(lmdb);
    lmdb_backend_close(lmdb);
    free(isam_path);
    free(ops);
    return 0;
}
