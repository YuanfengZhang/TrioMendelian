#include "vbt.h"

KHASH_MAP_INIT_STR(counts, uint64_t)
static void count(khash_t(counts) * counts, const char *group, const char *label,
                  const char *state) {
  kstring_t key = {0, 0, NULL};
  CHECK(ksprintf(&key, "%s%s\t%s", group, label, state) >= 0);
  int added;
  khint_t i = kh_put(counts, counts, key.s, &added);
  CHECK(added >= 0);
  if (added)
    kh_val(counts, i) = 0;
  else
    free(key.s);
  kh_val(counts, i)++;
}
static int autosome(const char *s) {
  if (s[0] < '1' || s[0] > '9')
    return 0;
  if (!s[1])
    return 1;
  return (s[0] == '1' || s[0] == '2') && s[1] >= '0' && s[1] <= (s[0] == '1' ? '9' : '2') && !s[2];
}
/* MCP truth follows the Python scalar FORMAT contract (missing is false). */
static int mismatch(Input *v) {
  bcf_fmt_t *fmt = bcf_get_fmt(v->h, v->r, "MCP");
  if (!fmt)
    return 0;
  int cap = 0, truth = 0;
  int type = bcf_hdr_id2type(v->h, BCF_HL_FMT, fmt->id);
  if (type == BCF_HT_STR) {
    char **a = NULL;
    CHECK(bcf_get_format_string(v->h, v->r, "MCP", &a, &cap) > 0);
    for (int i = 0; i < 3; i++)
      truth |= a[i][0] != 0;
    free(a[0]);
    free(a);
  } else if (type == BCF_HT_INT) {
    int32_t *a = NULL;
    int n = bcf_get_format_int32(v->h, v->r, "MCP", &a, &cap);
    CHECK(n > 0);
    for (int i = 0; i < n; i++)
      truth |= a[i] != bcf_int32_missing && a[i] != bcf_int32_vector_end && a[i] != 0;
    free(a);
  } else
    fail("unexpected MCP type");
  return truth;
}
static void header(Input *v, const char *name, const char *desc) {
  int id = bcf_hdr_id2int(v->h, BCF_DT_ID, name);
  if (bcf_hdr_idinfo_exists(v->h, BCF_HL_INFO, id))
    return;
  kstring_t s = {0, 0, NULL};
  CHECK(ksprintf(&s, "##INFO=<ID=%s,Number=1,Type=String,Description=\"%s\">", name, desc) >= 0);
  CHECK(!bcf_hdr_append(v->h, s.s));
  free(s.s);
}
/* Match pysam VariantFile.write after XY classification has used the input span. */
static void sync_end(Input *v) {
  bcf1_t *r = v->r;
  int symbolic = 0;
  for (int i = 1; i < r->n_allele; i++) {
    const char *alt = r->d.allele[i];
    if (*alt == '<' && alt[strlen(alt) - 1] == '>') {
      symbolic = 1;
      break;
    }
  }
  if (!symbolic && (!r->n_allele || r->rlen == (hts_pos_t)strlen(r->d.allele[0]))) {
    if (bcf_get_info(v->h, r, "END"))
      CHECK(!bcf_update_info_int32(v->h, r, "END", NULL, 0));
  } else {
    CHECK(r->pos <= INT32_MAX - r->rlen);
    int32_t stop = (int32_t)(r->pos + r->rlen);
    CHECK(!bcf_update_info_int32(v->h, r, "END", &stop, 1));
  }
}
int main(int argc, char **argv) {
  int assume = argc == 8 && EQ(argv[7], "--miss-as-ref");
  if (argc != 7 && !assume)
    fail("usage: trio-evaluate INPUT OUTPUT TOOL ORIGINAL-OR-EMPTY SCRATCH-DB "
         "NATIVE-XY(0|1) [--miss-as-ref]");
  Input v = open_input(argv[1]);
  CHECK(bcf_hdr_nsamples(v.h) == 3);
  const char *tool = argv[3];
  int vbt = EQ(tool, "vbt"), bc = EQ(tool, "bcftools"), rtg = EQ(tool, "rtgtools"),
      sv = EQ(tool, "survivor") || EQ(tool, "jasmine");
  Original o = {.path = vbt && *argv[4] ? argv[4] : NULL, .dbpath = argv[5]};
  if (o.path)
    init_original(&o);
  header(&v, "MC_STATUS", "Common Mendelian status");
  header(&v, "MC_REASON", "Reason for status");
  header(&v, "MC_TOOL", "Native analysis tool");
  if (assume) {
    header(&v, "MC_ASSUMED_PARENT", "Parent provisionally treated as reference");
    header(&v, "MC_ASSUMED_SOURCE", "Original genotype evidence: no_call or no_record");
  }
  CHECK(!bcf_hdr_sync(v.h));
  htsFile *out = bcf_open(argv[2], "wz");
  CHECK(out && !bcf_hdr_write(out, v.h));
  khash_t(counts) *counts = kh_init(counts);
  CHECK(counts);
  int32_t *gt = NULL;
  int cap = 0;
  char *reply = NULL;
  size_t replycap = 0;
  // Runs of identical native labels need only one Python contract check.
  char *last_native = NULL, *last_decision = NULL;
  while (advance(&v)) {
    bcf1_t *r = v.r;
    bcf_unpack(r, BCF_UN_STR);
    const char *chrom = bcf_hdr_id2name(v.h, r->rid),
               *bare = strncmp(chrom, "chr", 3) ? chrom : chrom + 3;
    int xy = EQ(bare, "X") || EQ(bare, "Y");
    int n = bcf_get_genotypes(v.h, r, &gt, &cap);
    int w = n > 0 ? n / 3 : 0;
    const GT *mapped = vbt && (!xy || assume) ? lookup(&o, &v) : NULL;
    const GT *orig = xy ? NULL : mapped;
    if (orig) {
      w = orig->n;
      int32_t *a = realloc(gt, 3 * (size_t)w * sizeof(*a));
      CHECK(a);
      gt = a;
      cap = w * 3;
      for (int i = 0; i < 3; i++)
        memcpy(gt + w * v.role[i], orig->a + i * w, w * sizeof(*a));
      CHECK(!bcf_update_genotypes(v.h, r, gt, 3 * w));
    }
    if (sv) {
      char *vec = info(&v, "SUPP_VEC");
      if (!vec || strlen(vec) != 3 || strspn(vec, "01") != 3)
        fail("Missing or invalid three-sample SUPP_VEC");
      char *refs = info(&v, "SV_REF_VEC");
      if (refs && (strlen(refs) != 3 || strspn(refs, "01") != 3))
        fail("Invalid SV_REF_VEC");
      if (strchr(vec, '0')) {
        int nw = w < 2 ? 2 : w;
        int32_t *a = malloc(3 * (size_t)nw * sizeof(*a));
        CHECK(a);
        for (int i = 0; i < 3; i++)
          for (int j = 0; j < nw; j++) {
            int k = v.role[i];
            a[k * nw + j] = vec[i] == '0' && !(refs && refs[i] == '1') ? (j < 2 ? 0 : bcf_int32_vector_end)
                                          : (j < w ? gt[k * w + j] : bcf_int32_vector_end);
          }
        free(gt);
        gt = a;
        w = nw;
        cap = 3 * w;
        CHECK(!bcf_update_genotypes(v.h, r, gt, 3 * w));
      }
      free(refs);
      free(vec);
    }
    const char *state = "not_evaluable", *why = "missing_GT", *region = "autosome";
    int len[3] = {0}, missing = 0;
    for (int i = 0; i < 3; i++) {
      for (int j = 0; j < w; j++) {
        int a = gt[v.role[i] * w + j];
        if (a == bcf_int32_vector_end)
          break;
        len[i]++;
        missing |= bcf_gt_is_missing(a);
      }
      missing |= !len[i];
    }
    if (sv && bcf_get_info(v.h, r, "SV_MIXED_MEMBERS"))
      why = "distinct_source_alleles";
    else if (xy) {
      if (vbt && EQ(argv[6], "1"))
        fail("VBT legacy trio stream must exclude XY");
      int cached = 0;
      if (vbt || bc || rtg) {
        kstring_t fields = {0, 0, NULL};
        const char *tags[] = {"XY_STATUS", "XY_REASON", "XY_REGION"};
        for (int i = 0; i < 3; i++) {
          char *s = info(&v, tags[i]);
          CHECK(kputc('\t', &fields) >= 0);
          CHECK(kputs(s ? s : "", &fields) >= 0);
          free(s);
        }
        cached = last_native && EQ(fields.s, last_native);
        if (!cached) {
          printf("N\t%s\t%" PRId64 "%s", chrom, (int64_t)r->pos + 1, fields.s);
          free(last_native);
          last_native = fields.s;
        } else
          free(fields.s);
      } else {
        printf("X\t%s\t%" PRId64 "\t%" PRId64 "\t%s\t", chrom, (int64_t)r->pos,
               (int64_t)(r->pos + r->rlen), r->d.allele[0]);
        for (int j = 1; j < r->n_allele; j++)
          printf("%s%s", j > 1 ? "," : "", r->d.allele[j]);
        for (int i = 0; i < 3; i++) {
          putchar('\t');
          for (int j = 0; j < len[i]; j++)
            printf("%s%d", j ? "," : "", bcf_gt_allele(gt[v.role[i] * w + j]));
        }
      }
      if (!cached) {
        putchar('\n');
        CHECK(!fflush(stdout));
        CHECK(getline(&reply, &replycap, stdin) > 0);
        reply[strcspn(reply, "\n")] = 0;
        if (vbt || bc || rtg) {
          free(last_decision);
          CHECK((last_decision = strdup(reply)));
        }
      } else
        strcpy(reply,
               last_decision); // Same saved reply, buffer is still large enough.
      char *p = strchr(reply, '\t');
      CHECK(p);
      *p++ = 0;
      char *q = strchr(p, '\t');
      CHECK(q);
      *q++ = 0;
      state = reply;
      why = p;
      region = q;
    } else if (vbt && !orig)
      why = "representation_not_exactly_mappable";
    else if (!missing) {
      if (!autosome(bare)) {
        state = "unsupported";
        why = "sex_or_noncanonical_contig";
      } else if (len[0] != 2 || len[1] != 2 || len[2] != 2) {
        state = "unsupported";
        why = "non_diploid";
      } else if (vbt) {
        int md = integer(&v, "MD");
        state = md == 1 ? "consistent" : md == 2 ? "violation" : "not_evaluable";
        why = "native_MD";
      } else if (bc) {
        bcf_info_t *e = bcf_get_info(v.h, r, "MERR");
        if (!e)
          why = "native_annotation_absent";
        else {
          state = (e->type == BCF_BT_NULL || integer(&v, "MERR")) ? "violation" : "consistent";
          why = "native_MERR";
        }
      } else if (rtg) {
        if (mismatch(&v)) {
          state = "unsupported";
          why = "native_ploidy_mismatch";
        } else if (bcf_get_info(v.h, r, "MCU"))
          why = "native_MCU";
        else {
          state = bcf_get_info(v.h, r, "MCV") ? "violation" : "consistent";
          why = "native_MCV";
        }
      } else {
        int good = 0;
        int c0 = bcf_gt_allele(gt[v.role[2] * w]), c1 = bcf_gt_allele(gt[v.role[2] * w + 1]);
        for (int i = 0; i < 2; i++)
          for (int j = 0; j < 2; j++) {
            int m = bcf_gt_allele(gt[v.role[0] * w + i]), f = bcf_gt_allele(gt[v.role[1] * w + j]);
            good |= (m == c0 && f == c1) || (m == c1 && f == c0);
          }
        state = good ? "consistent" : "violation";
        why = "transmission";
      }
    }
    // Adapter proof describes the unfiltered source and exact event mapping.
    // Never substitute into the htslib genotype buffer or rewrite native labels.
    int mapped_proof = vbt && mapped && o.exact_unique && o.missing_proof &&
                       (autosome(bare) || (xy && !strncmp(region, "X_PAR", 5) &&
                        (EQ(why, "required_gt_missing") || EQ(state, "consistent") || EQ(state, "violation"))));
    if (assume && (mapped_proof || (!vbt && EQ(state, "not_evaluable") &&
        ((autosome(bare) && EQ(why, "missing_GT")) ||
         (xy && !strncmp(region, "X_PAR", 5) && EQ(why, "required_gt_missing"))))) &&
        (!vbt || mapped_proof) && (!rtg || !mismatch(&v))) {
      char *owned = vbt ? NULL : info(&v, "TRIO_MISSING_PROOF");
      const char *proof = vbt ? o.missing_proof : owned;
      int parent = proof && !strncmp(proof, "mother:", 7) ? 0 :
                   proof && !strncmp(proof, "father:", 7) ? 1 : -1;
      if (parent >= 0 && (EQ(proof + 7, "no_call") || EQ(proof + 7, "no_record"))) {
        int a[3][2] = {{0}}, valid = 1;
        for (int i = 0; i < 3 && valid; i++) {
          valid = mapped_proof ? mapped->n == 2 : len[i] == 2;
          for (int j = 0; j < 2 && valid; j++) {
            int32_t value = mapped_proof ? mapped->a[2 * i + j] : gt[w * v.role[i] + j];
            if (value == bcf_int32_vector_end) { valid = 0; break; }
            int allele = bcf_gt_allele(value);
            if (i == parent) valid = allele == -1;
            else { valid = allele >= 0 && allele < r->n_allele; a[i][j] = allele; }
          }
        }
        if (valid) {
          int good = 0;
          for (int i = 0; i < 2; i++) for (int j = 0; j < 2; j++)
            good |= (a[0][i] == a[2][0] && a[1][j] == a[2][1]) ||
                    (a[0][i] == a[2][1] && a[1][j] == a[2][0]);
          state = good ? "consistent_assumed_ref" : "violation_assumed_ref";
          why = "trio_assumed_ref_transmission";
          CHECK(!bcf_update_info_string(v.h, r, "MC_ASSUMED_PARENT", roles[parent]));
          CHECK(!bcf_update_info_string(v.h, r, "MC_ASSUMED_SOURCE", proof + 7));
        }
      }
      free(owned);
    }
    CHECK(!bcf_update_info_string(v.h, r, "MC_STATUS", state) &&
          !bcf_update_info_string(v.h, r, "MC_REASON", why) &&
          !bcf_update_info_string(v.h, r, "MC_TOOL", tool));
    sync_end(&v);
    CHECK(!bcf_write(out, v.h, r));
    char *svtype = info(&v, "SVTYPE");
    int snv = 1;
    for (int j = 1; j < r->n_allele; j++)
      snv &= strlen(r->d.allele[0]) == 1 && strlen(r->d.allele[j]) == 1;
    count(counts, "region:", region, state);
    count(counts, "reason:", why, state);
    count(counts, "", chrom, state);
    count(counts, "type:", svtype ? svtype : snv ? "SNV" : "INDEL", state);
    count(counts, "", "", state);
    free(svtype);
  }
  CHECK(!bcf_close(out));
  CHECK(!tbx_index_build(argv[2], 0, &tbx_conf_vcf));
  for (khint_t i = 0; i < kh_end(counts); i++)
    if (kh_exist(counts, i)) {
      printf("C\t%s\t%" PRIu64 "\n", kh_key(counts, i), kh_val(counts, i));
      free((void *)kh_key(counts, i));
    }
  kh_destroy(counts, counts);
  if (o.path) {
    clear_site(&o);
    kh_destroy(site, o.site);
    close_input(&o.v);
    if (o.db) {
      sqlite3_finalize(o.get);
      sqlite3_close(o.db);
    }
  }
  free(last_native);
  free(last_decision);
  free(reply);
  free(gt);
  close_input(&v);
  return 0;
}
