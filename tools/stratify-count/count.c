#define _POSIX_C_SOURCE 200809L
#include "parquet_index.h"
#include <ctype.h>
#include <errno.h>
#include <htslib/khash.h>
#include <htslib/tbx.h>
#include <htslib/vcf.h>
#include <inttypes.h>
#include <pthread.h>
#include <stdatomic.h>

static void fail(const char *s) {
  fprintf(stderr, "stratify-count: %s\n", s);
  exit(1);
}
static void *alloc(size_t n, size_t sz) {
  void *p = calloc(n ? n : 1, sz);
  if (!p)
    fail("out of memory");
  return p;
}
static char *copy(const char *s) {
  char *p = strdup(s);
  if (!p)
    fail("out of memory");
  return p;
}
#define GROW(v, n, cap)                                                        \
  do {                                                                         \
    if ((n) == (cap)) {                                                        \
      if ((cap) > SIZE_MAX / 2 / sizeof(*(v)))                                 \
        fail("overflow");                                                      \
      (cap) = (cap) ? 2 * (cap) : 16;                                          \
      (v) = realloc(v, (cap) * sizeof(*(v)));                                  \
      if (!(v))                                                                \
        fail("out of memory");                                                 \
    }                                                                          \
  } while (0)
typedef struct {
  int64_t beg, end, max;
  size_t id;
} Interval;
typedef struct {
  Interval *v;
  size_t n, cap;
} Contig;
KHASH_MAP_INIT_STR(map, Contig)
static khash_t(map) * regions;
static char **labels;
static size_t nl, lc;
static int64_t number(const char *s) {
  char *e;
  errno = 0;
  intmax_t x = strtoimax(s, &e, 10);
  if (!isdigit((unsigned char)*s) || *e || errno || x > INT64_MAX)
    fail("invalid integer");
  return x;
}
// Augment each median with the maximum end in its subtree.
static int64_t build(Interval *v, size_t a, size_t b) {
  if (a == b)
    return 0;
  size_t m = a + (b - a) / 2;
  int64_t x = build(v, a, m), y = build(v, m + 1, b);
  x = x > y ? x : y;
  return v[m].max = x > v[m].end ? x : v[m].end;
}
KHASH_SET_INIT_STR(label_set)
static khash_t(label_set) *label_names;
static int started;
static void add_label(int64_t id, const char *name) {
  if (started || id < 0 || (uint64_t)id != nl || !*name || strpbrk(name, "\t\r\n"))
    fail("invalid index label");
  GROW(labels, nl, lc);
  labels[nl] = copy(name);
  int fresh;
  kh_put(label_set, label_names, labels[nl++], &fresh);
  if (fresh < 0) fail("out of memory");
  if (!fresh) fail("duplicate index label");
}
static void add_interval(const char *chrom, int64_t beg, int64_t end, int64_t id) {
  started = 1;
  if (!*chrom || strpbrk(chrom, "\t\r\n") || beg < 0 || end <= beg || id < 0 || (uint64_t)id >= nl)
    fail("invalid interval");
  Interval z = {.beg = beg, .end = end, .id = (size_t)id};
  int fresh;
  khint_t k = kh_put(map, regions, chrom, &fresh);
  if (fresh < 0)
    fail("out of memory");
  if (fresh) {
    kh_key(regions, k) = copy(chrom);
    kh_val(regions, k) = (Contig){0};
  }
  Contig *c = &kh_val(regions, k);
  if (c->n && z.beg < c->v[c->n - 1].beg)
    fail("unsorted index");
  GROW(c->v, c->n, c->cap);
  c->v[c->n++] = z;
}
static void load(const char *path) {
  regions = kh_init(map);
  label_names = kh_init(label_set);
  if (!regions || !label_names)
    fail("out of memory");
  read_parquet_index(path, add_label, add_interval);
  kh_destroy(label_set, label_names);
  if (!nl) fail("index has no labels");
  for (khint_t k = 0; k < kh_end(regions); k++)
    if (kh_exist(regions, k)) {
      Contig c = kh_val(regions, k);
      build(c.v, 0, c.n);
    }
}
typedef uint64_t Counts[6];
typedef struct {
  Counts *counts;
  char *seen;
  size_t *hits, n;
  char *info[3];
  int cap[3];
} Worker;
static void query(Worker *w, Interval *v, size_t a, size_t b, int64_t lo,
                  int64_t hi, int ins) {
  if (a == b)
    return;
  size_t m = a + (b - a) / 2;
  Interval z = v[m];
  if (z.max <= lo)
    return;
  query(w, v, a, m, lo, hi, ins);
  if (z.beg >= hi)
    return;
  if (z.end > lo && (!ins || (z.beg <= lo && z.end >= hi)) && !w->seen[z.id]) {
    w->seen[z.id] = 1;
    w->hits[w->n++] = z.id;
  }
  query(w, v, m + 1, b, lo, hi, ins);
}
static int lookup(const char *s, const char *const *v) {
  for (int i = 0; v[i]; i++)
    if (!strcmp(s, v[i]))
      return i;
  return -1;
}
static int status(Worker *w, bcf_hdr_t *h, bcf1_t *r, int child) {
  const char *tags[] = {child ? "XY_STATUS" : "MC_STATUS", "XY_REASON",
                        "XY_REGION"};
  int missing = 0, bad = 0;
  for (int i = 0; i < (child ? 3 : 1); i++) {
    int n = bcf_get_info_string(h, r, tags[i], &w->info[i], &w->cap[i]);
    if (n == -1 || n == -3)
      missing = 1;
    else if (n < 0)
      bad = 1;
  }
  if (child && missing)
    return 2;
  if (bad || missing)
    fail("missing or malformed status");
  const char *states[] = {"consistent", "violation", "not_evaluable",
                          "unsupported", "consistent_assumed_ref",
                          "violation_assumed_ref", NULL};
  int s = lookup(w->info[0], states);
  if (s < 0)
    fail("invalid status");
  if (child) {
    static const char *const reasons[] = {"pass",
                                          "mendelian_violation",
                                          "female_y_nonpar",
                                          "unsupported_variant",
                                          "unsupported_replay",
                                          "unknown_child_sex",
                                          "missing_region_resources",
                                          "unclassified_region",
                                          "boundary_crossing",
                                          "par_requires_ypar_masked",
                                          "y_par_excluded",
                                          "required_gt_missing",
                                          "unexpected_ploidy",
                                          "haploid_heterozygous",
                                          "all_required_reference",
                                          NULL};
    static const char *const names[] = {
        "X_PAR1", "X_PAR2",   "X_PAR",        "X_nonPAR", "Y_PAR1", "Y_PAR2",
        "Y_PAR",  "Y_nonPAR", "unclassified", "autosome", NULL};
    int i = lookup(w->info[1], reasons);
    if (i < 0 || lookup(w->info[2], names) < 0 ||
        s != (i < 2   ? i
              : i < 5 ? 3
                      : 2))
      fail("invalid native XY contract");
  }
  return s;
}
static void record(Worker *w, bcf_hdr_t *h, bcf1_t *r, int child) {
  if (r->errcode || bcf_unpack(r, BCF_UN_STR) < 0 || r->rid < 0 || r->pos < 0)
    fail("invalid VCF record");
  int s = status(w, h, r, child);
  khint_t k = kh_get(map, regions, bcf_hdr_id2name(h, r->rid));
  if (k == kh_end(regions))
    return;
  Contig c = kh_val(regions, k);
  const char *ref = r->d.allele[0];
  size_t nr = strlen(ref);
  if (nr > (uint64_t)(INT64_MAX - r->pos))
    fail("coordinate overflow");
  for (int i = 1; i < r->n_allele; i++) {
    const char *alt = r->d.allele[i];
    size_t na = strlen(alt), end = nr, pre = 0;
    int ins = 0;
    int64_t lo = r->pos, hi = lo + nr;
    if (*alt == '<') {
      int64_t *val = NULL;
      int cap = 0;
      int n = bcf_get_info_int64(h, r, "END", &val, &cap);
      if (n == 1 && val[0] > lo)
        hi = val[0];
      free(val);
    } else if (!strpbrk(alt, "[].*") && na) {
      while (end && na && ref[end - 1] == alt[na - 1]) {
        end--;
        na--;
      }
      while (pre < end && pre < na && ref[pre] == alt[pre])
        pre++;
      hi = lo + end;
      lo += pre;
      if (lo == hi) {
        uint64_t length = h->id[BCF_DT_CTG][r->rid].val->info[0];
        if (na == pre || !lo || (length && (uint64_t)lo >= length))
          continue;
        if (hi == INT64_MAX)
          fail("coordinate overflow");
        lo--;
        hi++;
        ins = 1;
      }
    }
    query(w, c.v, 0, c.n, lo, hi, ins);
  }
  while (w->n) {
    size_t id = w->hits[--w->n];
    w->seen[id] = 0;
    w->counts[id][s]++;
  }
}
static const char *primary;
static tbx_t *tb;
static hts_idx_t *bi;
static const char **seq;
static int ns;
static atomic_int next;
static void scan(Worker *w, const char *path, int child, int indexed) {
  htsFile *fp = bcf_open(path, "r");
  bcf_hdr_t *h = fp ? bcf_hdr_read(fp) : NULL;
  bcf1_t *r = bcf_init();
  if (!h || !r)
    fail(path);
  int rc;
  kstring_t line = {0, 0, NULL};
  if (!indexed) {
    while ((rc = bcf_read(fp, h, r)) == 0)
      record(w, h, r, child);
    if (rc != -1)
      fail("VCF read error");
  } else {
    int j;
    while ((j = atomic_fetch_add(&next, 1)) < ns) {
      int tid = tb ? tbx_name2id(tb, seq[j]) : bcf_hdr_name2id(h, seq[j]);
      hts_itr_t *it = tb ? tbx_itr_queryi(tb, tid, 0, HTS_POS_MAX)
                         : bcf_itr_queryi(bi, tid, 0, HTS_POS_MAX);
      if (!it)
        fail("cannot query contig");
      while ((rc = tb ? tbx_itr_next(fp, tb, it, &line)
                      : bcf_itr_next(fp, it, r)) >= 0) {
        if (tb && vcf_parse(&line, h, r) < 0)
          fail("invalid VCF line");
        record(w, h, r, 0);
      }
      if (rc != -1)
        fail("index read error");
      hts_itr_destroy(it);
    }
  }
  free(line.s);
  bcf_destroy(r);
  bcf_hdr_destroy(h);
  if (hts_close(fp))
    fail("VCF close error");
}
static void *run(void *arg) {
  scan(arg, primary, 0, 1);
  return NULL;
}
static void ratio(FILE *f, uint64_t a, uint64_t b) {
  if (b)
    fprintf(f, "%.8f", (double)a / b);
  else
    fputs("NA", f);
}
int main(int argc, char **argv) {
  const char *index = NULL, *child = NULL, *out = NULL;
  int workers = 0, child_scored = 0;
  for (int i = 1; i < argc; i += 2) {
    if (i + 1 >= argc)
      fail("missing option value");
    char *v = argv[i + 1];
    if (!strcmp(argv[i], "--index")) {
      if (index) fail("specify exactly one index");
      index = v;
    }
    else if (!strcmp(argv[i], "--vcf"))
      primary = v;
    else if (!strcmp(argv[i], "--child-xy") || !strcmp(argv[i], "--child-scored")) {
      if (child) fail("only one child XY stream is allowed");
      child_scored = !strcmp(argv[i], "--child-scored");
      child = v;
    }
    else if (!strcmp(argv[i], "--output"))
      out = v;
    else if (!strcmp(argv[i], "--workers")) {
      int64_t n = number(v);
      if (n > INT_MAX)
        fail("invalid workers");
      workers = n;
    } else
      fail("unknown option");
  }
  if (!index || !primary || !out || workers < 1)
    fail("required: --index PARQUET --vcf FILE [--child-xy FILE] --workers N "
         "--output TSV");
  load(index);
  if (workers > 1) {
    htsFile *f = hts_open(primary, "r");
    if (!f)
      fail(primary);
    bcf_hdr_t *h = bcf_hdr_read(f);
    if (!h)
      fail(primary);
    if (hts_get_format(f)->format == bcf) {
      bi = bcf_index_load(primary);
      if (bi)
        seq = bcf_index_seqnames(bi, h, &ns);
    } else {
      tb = tbx_index_load(primary);
      if (tb)
        seq = tbx_seqnames(tb, &ns);
    }
    if (!tb && !bi)
      fail("parallel primary input requires an index");
    if (ns && !seq)
      fail("cannot read index contigs");
    for (int i = 0; i < ns; i++)
      seq[i] = copy(seq[i]);
    bcf_hdr_destroy(h);
    hts_close(f);
    if (workers > ns)
      workers = ns ? ns : 1;
  }
  Worker *w = alloc(workers, sizeof(*w));
  pthread_t *th = alloc(workers, sizeof(*th));
  for (int j = 0; j < workers; j++) {
    w[j].counts = alloc(nl, sizeof(Counts));
    w[j].hits = alloc(nl, sizeof(size_t));
    w[j].seen = alloc(nl, 1);
    if (workers > 1 && pthread_create(th + j, NULL, run, w + j))
      fail("cannot create thread");
  }
  if (workers == 1)
    scan(w, primary, 0, 0);
  else
    for (int j = 0; j < workers; j++)
      if (pthread_join(th[j], NULL))
        fail("cannot join thread");
  if (child)
    scan(w, child, !child_scored, 0);
  FILE *f = fopen(out, "wb");
  if (!f)
    fail(out);
  fputs("stratum\ttotal\tconsistent\tviolation\tnot_"
        "evaluable\tunsupported\tevaluable\tevaluable_fraction\tconsistency_"
        "rate\tconsistent_assumed_ref\tviolation_assumed_ref\tevaluable_with_assumed_ref\tconsistency_rate_with_assumed_ref\n",
        f);
  for (size_t i = 0; i < nl; i++) {
    uint64_t *c = w[0].counts[i];
    for (int j = 1; j < workers; j++)
      for (int s = 0; s < 6; s++)
        c[s] += w[j].counts[i][s];
    uint64_t e = c[0] + c[1], n = e + c[2] + c[3] + c[4] + c[5];
    fprintf(f, "%s\t%" PRIu64, labels[i], n);
    for (int s = 0; s < 4; s++)
      fprintf(f, "\t%" PRIu64, c[s]);
    fprintf(f, "\t%" PRIu64 "\t", e);
    ratio(f, e, n);
    fputc('\t', f);
    ratio(f, c[0], e);
    uint64_t combined = e + c[4] + c[5];
    fprintf(f, "\t%" PRIu64 "\t%" PRIu64 "\t%" PRIu64 "\t", c[4], c[5], combined);
    ratio(f, c[0] + c[4], combined);
    fputc('\n', f);
    free(labels[i]);
  }
  if (ferror(f) || fclose(f))
    fail("output write error");
  free(labels);
  for (int j = 0; j < workers; j++) {
    free(w[j].counts);
    free(w[j].hits);
    free(w[j].seen);
    for (int s = 0; s < 3; s++)
      free(w[j].info[s]);
  }
  free(w);
  free(th);
  for (int j = 0; j < ns; j++)
    free((void *)seq[j]);
  free(seq);
  if (tb)
    tbx_destroy(tb);
  hts_idx_destroy(bi);
  for (khint_t k = 0; k < kh_end(regions); k++)
    if (kh_exist(regions, k)) {
      free((void *)kh_key(regions, k));
      free(kh_val(regions, k).v);
    }
  kh_destroy(map, regions);
  return 0;
}
