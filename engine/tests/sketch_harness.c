// minimap2's own mm_sketch on sequences from stdin (one per line): prints minimizer hashes
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include "minimap.h"
#include "mmpriv.h"
int main(int argc, char *argv[]) {
    int w = atoi(argv[1]), k = atoi(argv[2]);
    char *line = NULL; size_t cap = 0; ssize_t n;
    while ((n = getline(&line, &cap, stdin)) > 0) {
        if (line[n-1] == '\n') line[--n] = 0;
        mm128_v p = {0,0,0};
        if (n > 0) mm_sketch(0, line, n, w, k, 0, 0, &p);
        for (size_t i = 0; i < p.n; ++i) printf(i ? " %llu" : "%llu", (unsigned long long)(p.a[i].x >> 8));
        printf("\n");
        free(p.a);
    }
    return 0;
}
