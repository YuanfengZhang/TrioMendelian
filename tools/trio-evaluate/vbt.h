#define _POSIX_C_SOURCE 200809L
#include <htslib/khash.h>
#include <htslib/tbx.h>
#include <htslib/vcf.h>
#include <inttypes.h>
#include <sqlite3.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

static void fail(const char *message) {
  fprintf(stderr, "trio-evaluate: %s\n", message);
  exit(1);
}
#define CHECK(x)                                                                                   \
  do {                                                                                             \
    if (!(x))                                                                                      \
      fail(#x);                                                                                    \
  } while (0)
#define EQ(a, b) (!strcmp((a), (b)))
static const char *roles[] = {"mother", "father", "child"};
typedef struct {
  htsFile *f;
  bcf_hdr_t *h;
  bcf1_t *r;
  int role[3];
} Input;
static Input open_input(const char *path) {
  Input v = {0};
  CHECK((v.f = bcf_open(path, "r")));
  CHECK((v.h = bcf_hdr_read(v.f)));
  CHECK((v.r = bcf_init()));
  for (int i = 0; i < 3; i++)
    CHECK((v.role[i] = bcf_hdr_id2int(v.h, BCF_DT_SAMPLE, roles[i])) >= 0);
  return v;
}
static int advance(Input *v) {
  int n = bcf_read(v->f, v->h, v->r);
  CHECK(n >= -1);
  return n == 0;
}
static void close_input(Input *v) {
  bcf_destroy(v->r);
  bcf_hdr_destroy(v->h);
  CHECK(!bcf_close(v->f));
}
static char *info(Input *v, const char *tag) {
  char *s = NULL;
  int cap = 0;
  if (bcf_get_info_string(v->h, v->r, tag, &s, &cap) < 0) {
    free(s);
    return NULL;
  }
  return s;
}
static int integer(Input *v, const char *tag) {
  int32_t *x = NULL;
  int cap = 0;
  int n = bcf_get_info_int32(v->h, v->r, tag, &x, &cap);
  int val = n == 1 && x[0] != bcf_int32_missing ? x[0] : 0;
  free(x);
  return val;
}
static char *alleles(bcf1_t *r) {
  kstring_t s = {0, 0, NULL};
  bcf_unpack(r, BCF_UN_STR);
  for (int i = 0; i < r->n_allele; i++) {
    if (i)
      CHECK(kputc('\t', &s) >= 0);
    CHECK(kputs(r->d.allele[i], &s) >= 0);
  }
  return s.s;
}
typedef struct {
  int n, unique, proof;
  int32_t a[];
} GT;
KHASH_MAP_INIT_STR(site, GT *)
typedef struct {
  const char *path, *dbpath;
  Input v;
  int live, rid, exact_unique;
  const char *missing_proof;
  hts_pos_t pos;
  khash_t(site) * site;
  sqlite3 *db;
  sqlite3_stmt *get;
} Original;
static const char *const vbt_proofs[] = {NULL, "mother:no_call", "mother:no_record",
                                         "father:no_call", "father:no_record"};
static GT *load_gt(Input *v) {
  int32_t *x = NULL;
  int cap = 0, n = bcf_get_genotypes(v->h, v->r, &x, &cap),
      w = n > 0 ? n / bcf_hdr_nsamples(v->h) : 1;
  GT *g = malloc(sizeof(*g) + 3 * (size_t)w * sizeof(*x));
  CHECK(g);
  g->n = w;
  g->unique = 1;
  g->proof = 0;
  char *proof = info(v, "TRIO_MISSING_PROOF");
  for (int i = 1; proof && i <= 4; i++)
    if (EQ(proof, vbt_proofs[i])) g->proof = i;
  free(proof);
  for (int i = 0; i < 3; i++)
    for (int j = 0; j < w; j++) {
      int a = n > 0 ? x[v->role[i] * w + j] : bcf_gt_missing;
      g->a[i * w + j] = a == bcf_int32_vector_end
                            ? a
                            : (bcf_gt_is_missing(a) ? 0 : bcf_gt_unphased(bcf_gt_allele(a)));
    }
  free(x);
  return g;
}
static void clear_site(Original *o) {
  for (khint_t i = 0; i < kh_end(o->site); i++)
    if (kh_exist(o->site, i)) {
      free((void *)kh_key(o->site, i));
      free(kh_val(o->site, i));
    }
  kh_clear(site, o->site);
}
/* Both keys use the original dictionary RID, zero-based position, and ordered
 * alleles. */
static void disk_index(Original *o) {
  fprintf(stderr, "trio-evaluate: input order differs; using on-disk VBT mapping\n");
  clear_site(o);
  close_input(&o->v);
  o->v = open_input(o->path);
  CHECK(sqlite3_open(o->dbpath, &o->db) == SQLITE_OK);
  CHECK(sqlite3_exec(o->db,
                     "PRAGMA journal_mode=OFF; PRAGMA synchronous=OFF; CREATE "
                     "TABLE gt(r INTEGER,p INTEGER,k TEXT,g BLOB,dupe INTEGER DEFAULT 0,PRIMARY "
                     "KEY(r,p,k)) WITHOUT ROWID; BEGIN",
                     NULL, NULL, NULL) == SQLITE_OK);
  sqlite3_stmt *ins;
  CHECK(sqlite3_prepare_v2(o->db, "INSERT INTO gt(r,p,k,g) VALUES(?,?,?,?) ON CONFLICT(r,p,k) DO UPDATE SET g=excluded.g,dupe=1", -1, &ins, NULL) ==
        SQLITE_OK);
  while (advance(&o->v)) {
    char *k = alleles(o->v.r);
    GT *g = load_gt(&o->v);
    CHECK(sqlite3_bind_int(ins, 1, o->v.r->rid) == SQLITE_OK &&
          sqlite3_bind_int64(ins, 2, o->v.r->pos) == SQLITE_OK &&
          sqlite3_bind_text(ins, 3, k, -1, free) == SQLITE_OK &&
          sqlite3_bind_blob64(ins, 4, g, sizeof(*g) + 3ULL * g->n * sizeof(int32_t), free) ==
              SQLITE_OK);
    CHECK(sqlite3_step(ins) == SQLITE_DONE && sqlite3_reset(ins) == SQLITE_OK);
  }
  CHECK(sqlite3_finalize(ins) == SQLITE_OK);
  CHECK(sqlite3_exec(o->db, "COMMIT", NULL, NULL, NULL) == SQLITE_OK);
  CHECK(sqlite3_prepare_v2(o->db, "SELECT g,dupe FROM gt WHERE r=? AND p=? AND k=?", -1, &o->get,
                           NULL) == SQLITE_OK);
}
/* Verify the entire original before trusting a merge: a late duplicate can
 * override an early match. */
static void init_original(Original *o) {
  o->site = kh_init(site);
  CHECK(o->site);
  o->v = open_input(o->path);
  int declared_contigs = o->v.h->n[BCF_DT_CTG];
  int rid = -1;
  hts_pos_t pos = -1;
  while (advance(&o->v)) {
    bcf1_t *r = o->v.r;
    if (r->rid < rid || (r->rid == rid && r->pos < pos)) {
      disk_index(o);
      return;
    }
    rid = r->rid;
    pos = r->pos;
  }
  // Reopening loses contigs inferred from an original without declarations.
  if (o->v.h->n[BCF_DT_CTG] != declared_contigs) {
    disk_index(o);
    return;
  }
  close_input(&o->v);
  o->v = open_input(o->path);
  o->live = advance(&o->v);
  o->rid = -1;
}
static const GT *lookup(Original *o, Input *q) {
  o->exact_unique = 0;
  o->missing_proof = NULL;
  if (!o->path)
    return NULL;
  const char *chrom = bcf_hdr_id2name(q->h, q->r->rid);
  int rid = bcf_hdr_name2id(o->v.h, chrom);
  hts_pos_t pos = q->r->pos;
  if (rid < 0)
    return NULL;
  if (!o->db && (rid < o->rid || (rid == o->rid && pos < o->pos)))
    disk_index(o);
  char *k = alleles(q->r);
  if (o->db) {
    sqlite3_stmt *s = o->get;
    CHECK(sqlite3_reset(s) == SQLITE_OK && sqlite3_bind_int(s, 1, rid) == SQLITE_OK &&
          sqlite3_bind_int64(s, 2, pos) == SQLITE_OK &&
          sqlite3_bind_text(s, 3, k, -1, free) == SQLITE_OK);
    int rc = sqlite3_step(s);
    CHECK(rc == SQLITE_ROW || rc == SQLITE_DONE);
    o->exact_unique = rc == SQLITE_ROW && !sqlite3_column_int(s, 1);
    const GT *g = rc == SQLITE_ROW ? sqlite3_column_blob(s, 0) : NULL;
    if (o->exact_unique) o->missing_proof = vbt_proofs[g->proof];
    return g;
  }
  if (o->rid != rid || o->pos != pos) {
    clear_site(o);
    o->rid = rid;
    o->pos = pos;
    bcf1_t *r = o->v.r;
    while (o->live && (r->rid < rid || (r->rid == rid && r->pos <= pos))) {
      if (r->rid == rid && r->pos == pos) {
        char *a = alleles(r);
        int added;
        khint_t i = kh_put(site, o->site, a, &added);
        CHECK(added >= 0);
        if (!added) {
          free(a);
          free(kh_val(o->site, i));
        }
        kh_val(o->site, i) = load_gt(&o->v);
        kh_val(o->site, i)->unique = added != 0;
      }
      o->live = advance(&o->v);
    }
  }
  khint_t i = kh_get(site, o->site, k);
  free(k);
  o->exact_unique = i != kh_end(o->site) && kh_val(o->site, i)->unique;
  const GT *g = i == kh_end(o->site) ? NULL : kh_val(o->site, i);
  if (o->exact_unique) o->missing_proof = vbt_proofs[g->proof];
  return g;
}
