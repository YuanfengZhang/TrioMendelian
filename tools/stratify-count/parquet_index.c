#include "parquet_index.h"
#include <arrow-glib/reader.h>
#include <arrow/c/abi.h>
#include <parquet-glib/arrow-file-reader.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

static void invalid(const char *path, const char *reason, GError *error) {
  fprintf(stderr, "stratify-count: %s: %s%s%s\n", path, reason,
          error ? ": " : "", error ? error->message : "");
  exit(1);
}

static int valid(const struct ArrowArray *a, int64_t i) {
  const uint8_t *bits = a->buffers[0];
  i += a->offset;
  return !bits || (bits[i / 8] & (1U << (i % 8)));
}

/* Arrow strings are slices, not C strings. Reuse one buffer per file. */
static const char *text(const char *path, const struct ArrowArray *a, int64_t i,
                        GString *scratch) {
  const int32_t *offset = (const int32_t *)a->buffers[1] + a->offset + i;
  int32_t n = offset[1] - offset[0];
  if (!n)
    return "";
  const char *p = (const char *)a->buffers[2] + offset[0];
  if (memchr(p, 0, n))
    invalid(path, "embedded NUL", NULL);
  g_string_truncate(scratch, 0);
  g_string_append_len(scratch, p, n);
  return scratch->str;
}

void read_parquet_index(const char *path, void (*label)(int64_t, const char *),
                        void (*interval)(const char *, int64_t, int64_t,
                                         int64_t)) {
  GError *err = NULL;
  GParquetArrowFileReader *file =
      gparquet_arrow_file_reader_new_path(path, &err);
  if (!file)
    invalid(path, "cannot open Parquet index", err);
  GArrowSchema *schema = gparquet_arrow_file_reader_get_schema(file, &err);
  if (!schema)
    invalid(path, "cannot read schema", err);
  const char *names[] = {"id", "label", "chrom", "lo", "hi"};
  const GArrowType types[] = {GARROW_TYPE_INT32, GARROW_TYPE_STRING,
                              GARROW_TYPE_STRING, GARROW_TYPE_INT64,
                              GARROW_TYPE_INT64};
  if (garrow_schema_n_fields(schema) != 5)
    invalid(path, "expected five columns", NULL);
  for (int i = 0; i < 5; ++i) {
    GArrowField *f = garrow_schema_get_field(schema, i);
    if (strcmp(garrow_field_get_name(f), names[i]) ||
        !garrow_field_is_nullable(f) ||
        garrow_data_type_get_id(garrow_field_get_data_type(f)) != types[i])
      invalid(path, "unexpected index schema", NULL);
    g_object_unref(f);
  }
  g_object_unref(schema);
  GString *scratch = g_string_new(NULL);
  int groups = gparquet_arrow_file_reader_get_n_row_groups(file);
  for (int g = 0; g < groups; ++g) {
    GArrowTable *table =
        gparquet_arrow_file_reader_read_row_group(file, g, NULL, 0, &err);
    if (!table)
      invalid(path, "cannot read row group", err);
    GArrowTableBatchReader *reader = garrow_table_batch_reader_new(table);
    GArrowRecordBatch *batch;
    while ((batch = garrow_record_batch_reader_read_next(
                GARROW_RECORD_BATCH_READER(reader), &err))) {
      gpointer raw = NULL;
      if (!garrow_record_batch_validate_full(batch, &err) ||
          !garrow_record_batch_export(batch, &raw, NULL, &err))
        invalid(path, "invalid column data", err);
      struct ArrowArray *rows = raw, **c = rows->children;
      const int32_t *ids = c[0]->buffers[1];
      const int64_t *los = c[3]->buffers[1], *his = c[4]->buffers[1];
      for (int64_t i = 0; i < rows->length; ++i) {
        int is_label = valid(c[1], i);
        if (!valid(c[0], i) || is_label == valid(c[2], i) ||
            is_label == valid(c[3], i) || is_label == valid(c[4], i))
          invalid(path, "invalid null pattern", NULL);
        int32_t id = ids[c[0]->offset + i];
        if (is_label)
          label(id, text(path, c[1], i, scratch));
        else
          interval(text(path, c[2], i, scratch), los[c[3]->offset + i],
                   his[c[4]->offset + i], id);
      }
      rows->release(rows);
      g_free(rows);
      g_object_unref(batch);
    }
    if (err)
      invalid(path, "cannot read column batch", err);
    g_object_unref(reader);
    g_object_unref(table);
  }
  g_string_free(scratch, TRUE);
  gparquet_arrow_file_reader_close(file);
  g_object_unref(file);
}
