#ifndef STRATIFY_PARQUET_INDEX_H
#define STRATIFY_PARQUET_INDEX_H
#include <stdint.h>

/* Callbacks consume borrowed strings synchronously, in file order. */
void read_parquet_index(const char *path, void (*label)(int64_t, const char *),
                        void (*interval)(const char *, int64_t, int64_t,
                                         int64_t));
#endif
