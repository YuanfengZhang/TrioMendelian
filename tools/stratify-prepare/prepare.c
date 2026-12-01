/* Private stream: native-endian IqqI header then chromosome bytes.
 * The launcher owns a unique working directory. Pairwise merge generations
 * bound descriptor count and run metadata independently of input size. */
#define _POSIX_C_SOURCE 200809L
#include <stdint.h>
#include <inttypes.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <unistd.h>

typedef struct {
  uint32_t len, id;
  int64_t lo, hi;
  char *name;
} Row;
typedef struct {
  Row *v;
  size_t count, cap, bytes, limit, runs;
  int phase;
} Sort;
static void fail(const char *s) {
  perror(s);
  exit(1);
}
static void invalid(void) {
  fputs("invalid sort stream or chunk size\n", stderr);
  exit(1);
}
static FILE *run(int phase, size_t gen, size_t n, const char *mode) {
  char path[100];
  snprintf(path, sizeof path, "%d-%zu-%zu", phase, gen, n);
  if (!mode) {
    if (unlink(path))
      fail("unlink");
    return NULL;
  }
  FILE *f = fopen(path, mode);
  if (!f)
    fail(path);
  return f;
}
static void closef(FILE *f) {
  if (fclose(f))
    fail("close");
}
static void put(FILE *f, const void *p, size_t n) {
  if (fwrite(p, 1, n, f) != n)
    fail("write");
}
static void get(FILE *f, void *p, size_t n) {
  if (fread(p, 1, n, f) != n)
    invalid();
}
static int readrow(FILE *f, Row *r) {
  size_t n = fread(&r->len, 1, 4, f);
  if (!n && feof(f) && !ferror(f))
    return 0;
  if (n != 4 || !r->len)
    invalid();
  get(f, &r->lo, 8);
  get(f, &r->hi, 8);
  get(f, &r->id, 4);
  r->name = malloc(r->len);
  if (!r->name)
    fail("malloc");
  get(f, r->name, r->len);
  return 1;
}
static void writerow(FILE *f, const Row *r) {
  put(f, &r->len, 4);
  put(f, &r->lo, 8);
  put(f, &r->hi, 8);
  put(f, &r->id, 4);
  put(f, r->name, r->len);
}
#define CMP(a, b) (((a) > (b)) - ((a) < (b)))
static int cmpname(const Row *a, const Row *b) {
  int c = memcmp(a->name, b->name, a->len < b->len ? a->len : b->len);
  return c ? c : CMP(a->len, b->len);
}
static int global(const void *x, const void *y) {
  const Row *a = x, *b = y;
  int c = cmpname(a, b);
  if (c)
    return c;
  c = CMP(a->lo, b->lo);
  if (c)
    return c;
  c = CMP(a->hi, b->hi);
  return c ? c : CMP(a->id, b->id);
}
static int label(const void *x, const void *y) {
  const Row *a = x, *b = y;
  int c = CMP(a->id, b->id);
  return c ? c : global(x, y);
}
static void flush(Sort *s) {
  if (!s->count)
    return;
  qsort(s->v, s->count, sizeof(Row), s->phase ? global : label);
  FILE *f = run(s->phase, 0, s->runs++, "wbx");
  for (size_t i = 0; i < s->count; i++) {
    writerow(f, &s->v[i]);
    free(s->v[i].name);
  }
  closef(f);
  s->count = s->bytes = 0;
}
static void append(Sort *s, Row r) {
  if (s->count == s->cap) {
    s->cap = s->cap ? 2 * s->cap : 1;
    Row *p = realloc(s->v, s->cap * sizeof(Row));
    if (!p)
      fail("realloc");
    s->v = p;
  }
  s->v[s->count++] = r;
  s->bytes += sizeof(Row) + r.len;
  if (s->bytes >= s->limit)
    flush(s);
}
static FILE *finish(Sort *s) {
  flush(s);
  free(s->v);
  size_t gen = 0;
  for (size_t n = s->runs; n > 1; n = (n + 1) / 2, gen++) {
    for (size_t i = 0; i < n; i += 2) {
      FILE *a = run(s->phase, gen, i, "rb"),
           *b = i + 1 < n ? run(s->phase, gen, i + 1, "rb") : NULL;
      FILE *out = run(s->phase, gen + 1, i / 2, "wbx");
      Row x, y;
      int ax = readrow(a, &x), by = b && readrow(b, &y);
      while (ax || by) {
        if (!by || (ax && (s->phase ? global : label)(&x, &y) <= 0)) {
          writerow(out, &x);
          free(x.name);
          ax = readrow(a, &x);
        } else {
          writerow(out, &y);
          free(y.name);
          by = readrow(b, &y);
        }
      }
      closef(out);
      closef(a);
      run(s->phase, gen, i, NULL);
      if (b) {
        closef(b);
        run(s->phase, gen, i + 1, NULL);
      }
    }
  }
  if (!s->runs)
    return NULL;
  FILE *last = run(s->phase, gen, 0, "rb");
  run(s->phase, gen, 0, NULL);
  return last;
}
static void union_label(Sort *first, Sort *second) {
  FILE *f = finish(first);
  Row r, p = {0};
  if (!f)
    return;
  while (readrow(f, &r)) {
    if (p.name && !cmpname(&p, &r) && r.lo <= p.hi) {
      if (r.hi > p.hi)
        p.hi = r.hi;
      free(r.name);
    } else {
      if (p.name)
        append(second, p);
      p = r;
    }
  }
  closef(f);
  append(second, p);
  *first = (Sort){.limit = first->limit};
}
int main(void) {
  size_t limit = 32u << 20;
  const char *v = getenv("STRATIFY_CHUNK_BYTES");
  if (v) {
    char *end;
    unsigned long n = strtoul(v, &end, 10);
    if (!n || *end || n > (1UL << 30))
      invalid();
    limit = n;
  }
  Sort first = {.limit = limit}, second = {.limit = limit, .phase = 1};
  Row r;
  uint32_t id = 0;
  while (readrow(stdin, &r)) {
    if (r.id < id)
      invalid();
    if (r.id != id)
      union_label(&first, &second);
    id = r.id;
    append(&first, r);
  }
  union_label(&first, &second);
  FILE *f = finish(&second);
  if (!f)
    return 0;
  while (readrow(f, &r)) {
    put(stdout, "I\t", 2);
    put(stdout, r.name, r.len);
    if (printf("\t%" PRId64 "\t%" PRId64 "\t%" PRIu32 "\n", r.lo, r.hi, r.id) < 0)
      fail("output");
    free(r.name);
  }
  closef(f);
  closef(stdout);
  return 0;
}
