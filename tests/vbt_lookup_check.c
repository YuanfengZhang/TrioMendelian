/* Check sorted and reordered original indexes against the same six native rows. */
#include "../tools/trio-evaluate/vbt.h"
int main(int argc, char **argv) {
  CHECK(argc == 5);
  Original o = {.path = argv[1], .dbpath = argv[3]};
  init_original(&o);
  CHECK(!!o.db == atoi(argv[4]));
  Input q = open_input(argv[2]);
  int rows = 0;
  while (advance(&q)) {
    int pos = q.r->pos + 1;
    const GT *g = lookup(&o, &q);
    CHECK(!!g == (pos != 300));
    CHECK(o.exact_unique == (pos != 200 && pos != 300));
    const char *expect = pos == 500 ? "mother:no_record" : pos == 700 ? "father:no_call" : NULL;
    CHECK(expect ? o.missing_proof && EQ(expect, o.missing_proof) : !o.missing_proof);
    ++rows;
  }
  CHECK(rows == 6);
  close_input(&q);
  clear_site(&o);
  kh_destroy(site, o.site);
  close_input(&o.v);
  if (o.db) { sqlite3_finalize(o.get); sqlite3_close(o.db); }
  return 0;
}
