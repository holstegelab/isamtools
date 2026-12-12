#include <stdarg.h>
#include <time.h>
#include <unistd.h>
#include <errno.h>

#include "common.h"

void die(const char *fmt, ...) {
    fputs("isamtools: ", stderr);
    va_list ap; va_start(ap, fmt);
    vfprintf(stderr, fmt, ap);
    va_end(ap);
    fputc('\n', stderr);
    exit(1);
}

void warnx_(const char *fmt, ...) {
    fputs("isamtools: ", stderr);
    va_list ap; va_start(ap, fmt);
    vfprintf(stderr, fmt, ap);
    va_end(ap);
    fputc('\n', stderr);
}

void *xmalloc(size_t n) {
    void *p = malloc(n ? n : 1);
    if (!p) die("out of memory");
    return p;
}
void *xcalloc(size_t n, size_t s) {
    void *p = calloc(n ? n : 1, s ? s : 1);
    if (!p) die("out of memory");
    return p;
}
void *xrealloc(void *p, size_t n) {
    void *q = realloc(p, n ? n : 1);
    if (!q) die("out of memory");
    return q;
}
char *xstrdup(const char *s) {
    if (!s) return NULL;
    size_t n = strlen(s) + 1;
    char *r = xmalloc(n);
    memcpy(r, s, n);
    return r;
}

int isam_has_path_suffix(const char *path, const char *suffix) {
    size_t path_len = strlen(path);
    size_t suffix_len = strlen(suffix);
    return path_len >= suffix_len &&
           strcmp(path + path_len - suffix_len, suffix) == 0;
}

int isam_is_view_index_path(const char *path) {
    return isam_has_path_suffix(path, ".isam");
}

int isam_is_store_index_path(const char *path) {
    return isam_has_path_suffix(path, ".ssam");
}

static char *index_path_for(const char *input_path, const char *extension) {
    size_t stem_len = strlen(input_path);
    if (isam_has_path_suffix(input_path, ".bam")) {
        stem_len -= 4;
    } else if (isam_has_path_suffix(input_path, ".cram")) {
        stem_len -= 5;
    } else if (isam_has_path_suffix(input_path, ".sam")) {
        stem_len -= 4;
    }

    size_t ext_len = strlen(extension);
    char *r = xmalloc(stem_len + ext_len + 1);
    memcpy(r, input_path, stem_len);
    memcpy(r + stem_len, extension, ext_len + 1);
    return r;
}

char *isam_index_path_for(const char *input_path) {
    return index_path_for(input_path, ".isam");
}

char *isam_store_index_path_for(const char *store_path) {
    return index_path_for(store_path, ".ssam");
}

static int path_is_absolute_or_uri(const char *path) {
    return path[0] == '/' || strstr(path, "://") != NULL;
}

char *isam_path_absolute(const char *path) {
    if (!path || path_is_absolute_or_uri(path)) return xstrdup(path);
    char *cwd = getcwd(NULL, 0);
    if (!cwd) die("getcwd failed: %s", strerror(errno));
    size_t prefix = strlen(cwd);
    char *resolved = xmalloc(prefix + 1 + strlen(path) + 1);
    memcpy(resolved, cwd, prefix);
    resolved[prefix] = '/';
    strcpy(resolved + prefix + 1, path);
    free(cwd);
    return resolved;
}

static char *path_in_index_dir(const char *index_path, const char *path) {
    const char *slash = strrchr(index_path, '/');
    if (!slash) return xstrdup(path);
    size_t prefix = (size_t)(slash - index_path) + 1;
    char *resolved = xmalloc(prefix + strlen(path) + 1);
    memcpy(resolved, index_path, prefix);
    strcpy(resolved + prefix, path);
    return resolved;
}

static char *join_dir(const char *dir, size_t dir_len, const char *path) {
    char *joined = xmalloc(dir_len + 1 + strlen(path) + 1);
    memcpy(joined, dir, dir_len);
    joined[dir_len] = '/';
    strcpy(joined + dir_len + 1, path);
    return joined;
}

/* A recorded relative path that does not resolve next to the index. Bundles
 * get moved, and older writers recorded paths relative to their working
 * directory instead of the index. Try, longest first, each tail of the
 * recorded path that still has a folder in it (store/canon.ssam) from the
 * index folder and each folder above it; then the bare file name next to the
 * index. Callers that link a store found this way check its identity. */
static char *find_moved(const char *index_path, const char *path) {
    const char *slash = strrchr(index_path, '/');
    char *where = slash ? xstrdup(index_path) : xstrdup(".");
    if (slash) where[slash - index_path + (slash == index_path)] = '\0';
    char *dir = realpath(where, NULL);
    free(where);
    for (const char *tail = path; dir && strchr(tail, '/');
         tail = strchr(tail, '/') + 1) {
        if (tail[0] == '/') continue;
        size_t len = strlen(dir);
        for (;;) {
            char *candidate = join_dir(dir, len, tail);
            if (access(candidate, F_OK) == 0) { free(dir); return candidate; }
            free(candidate);
            if (len <= 1) break;                       /* tried "/" */
            while (len > 1 && dir[len - 1] != '/') --len;
            if (len > 1) --len;                        /* parent folder */
        }
    }
    free(dir);
    const char *base = strrchr(path, '/');
    char *sibling = path_in_index_dir(index_path, base ? base + 1 : path);
    if (access(sibling, F_OK) == 0) return sibling;
    free(sibling);
    return NULL;
}

char *isam_path_relative_to_index_plain(const char *index_path, const char *path) {
    return path_in_index_dir(index_path, path);
}

char *isam_path_relative_to_index(const char *index_path, const char *path) {
    if (!path || strstr(path, "://")) return xstrdup(path);
    char *recorded = path[0] == '/' ? xstrdup(path)
                                    : path_in_index_dir(index_path, path);
    if (access(recorded, F_OK) == 0) return recorded;
    char *moved = find_moved(index_path, path[0] == '/' ? path + 1 : path);
    if (moved) { free(recorded); return moved; }
    return recorded;
}

char *now_iso8601(void) {
    char buf[40];
    time_t t = time(NULL);
    struct tm tm;
    gmtime_r(&t, &tm);
    strftime(buf, sizeof buf, "%Y-%m-%dT%H:%M:%SZ", &tm);
    return xstrdup(buf);
}

int64_t header_text_hash(const char *text) {
    if (!text) return 0;
    /* FNV-1a 64-bit */
    uint64_t h = 0xcbf29ce484222325ULL;
    for (const unsigned char *p = (const unsigned char *)text; *p; ++p) {
        h ^= *p;
        h *= 0x100000001b3ULL;
    }
    union { uint64_t u; int64_t i; } cast = { .u = h };
    return cast.i;
}
