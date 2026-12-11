#ifndef FILE_SHA256_H_
#define FILE_SHA256_H_

#ifdef __cplusplus
extern "C" {
#endif

enum { FILE_SHA256_HEX_SIZE = 65 };

void compute_file_sha256(const char *path, char hex[FILE_SHA256_HEX_SIZE]);

#ifdef __cplusplus
}
#endif

#endif
