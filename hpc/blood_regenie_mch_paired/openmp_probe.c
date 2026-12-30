#define _GNU_SOURCE
#include <omp.h>
#include <sched.h>
#include <stdio.h>
#include <stdlib.h>

/* Verify nested four-chain layout at the requested thread count. */
int main(int argc, char **argv) {
    int total = argc == 2 ? atoi(argv[1]) : 32;
    if (total != 32 && total != 64) return 2;
    int inner = total / 4;
    int cpus[64], count = 0, bad = 0;
    #pragma omp parallel num_threads(4)
    {
        if (omp_get_num_threads() != 4) {
            #pragma omp atomic
            bad++;
        }
        #pragma omp parallel num_threads(inner)
        {
            #pragma omp critical
            {
                if (omp_get_num_threads() != inner || count >= total) bad++;
                else cpus[count++] = sched_getcpu();
            }
        }
    }
    int unique = 0;
    for (int i = 0; i < count; ++i) {
        int seen = 0;
        for (int j = 0; j < i; ++j) if (cpus[i] == cpus[j]) seen = 1;
        if (!seen) unique++;
    }
    printf("OpenMP nested probe: workers=%d distinct_cpus=%d errors=%d\n", count, unique, bad);
    return (count == total && unique == total && bad == 0) ? 0 : 1;
}
