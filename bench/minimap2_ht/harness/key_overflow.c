#include <stdio.h>
#include <stdint.h>
int main(void) { // the expression of pe.c:90 for rid 3 at two positions
	int32_t rid = 3, rs_lo = (1<<30) - 100, rs_hi = (1<<30) + 100; int s = 1, rev = 0;
	uint64_t k_lo = (uint64_t)rid << 32 | rs_lo<<1 | (s^rev);
	uint64_t k_hi = (uint64_t)rid << 32 | rs_hi<<1 | (s^rev);
	printf("rs=%d key=%016llx\nrs=%d key=%016llx\n", rs_lo, (unsigned long long)k_lo, rs_hi, (unsigned long long)k_hi);
	return 0;
}
