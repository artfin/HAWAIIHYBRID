#ifndef HAWAII_TEST_REGISTRY_H
#define HAWAII_TEST_REGISTRY_H
#include <stddef.h>
#ifdef __cplusplus
extern "C" {
#endif
size_t regression_count(void);
const char *regression_name(size_t index);
int regression_run(const char *name);
int regression_snapshot(const char *name);
#ifdef __cplusplus
}
#endif
#endif
