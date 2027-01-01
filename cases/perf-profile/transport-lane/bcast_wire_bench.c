/* standalone micro-bench: time mpi_bcast of the chunked-body state payload
   (4*n doubles, n = nx*ny) at the probe's rank count, to bound the pure
   wire+sync cost vs the pack/unpack staging the rust side does around it.
   not part of the repo; scratch measurement only. */
#include <mpi.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

static double now(void) {
    struct timespec ts;
    clock_gettime(CLOCK_MONOTONIC, &ts);
    return ts.tv_sec + 1e-9 * ts.tv_nsec;
}

int main(int argc, char **argv) {
    int nx = 320, ny = 176, steps = 547;
    if (argc > 1) nx = atoi(argv[1]);
    if (argc > 2) ny = atoi(argv[2]);
    if (argc > 3) steps = atoi(argv[3]);
    MPI_Init(&argc, &argv);
    int rank, size;
    MPI_Comm_rank(MPI_COMM_WORLD, &rank);
    MPI_Comm_size(MPI_COMM_WORLD, &size);
    long n = (long)nx * ny;
    long n4 = 4 * n;
    double *buf = (double *)malloc(sizeof(double) * n4);
    double *scratch = (double *)malloc(sizeof(double) * n4);
    for (long i = 0; i < n4; i++) buf[i] = 0.01 * (i % 7);
    /* warmup */
    for (int w = 0; w < 5; w++) MPI_Bcast(buf, n4, MPI_DOUBLE, 0, MPI_COMM_WORLD);

    double t_wire = 0.0, t_pack = 0.0, t_unpack = 0.0;
    double t0 = now();
    for (int s = 0; s < steps; s++) {
        double a = now();
        /* pack: interleave 4 planar planes into the AoS wire buffer, the way
           mpi_bcast_state does (r,mx,my,e per cell). here scratch holds the
           4 planar planes. */
        for (long k = 0; k < n; k++) {
            buf[4*k+0] = scratch[k];
            buf[4*k+1] = scratch[n + k];
            buf[4*k+2] = scratch[2*n + k];
            buf[4*k+3] = scratch[3*n + k];
        }
        double b = now();
        MPI_Bcast(buf, n4, MPI_DOUBLE, 0, MPI_COMM_WORLD);
        double c = now();
        /* unpack: de-interleave back into 4 planar planes */
        for (long k = 0; k < n; k++) {
            scratch[k] = buf[4*k+0];
            scratch[n + k] = buf[4*k+1];
            scratch[2*n + k] = buf[4*k+2];
            scratch[3*n + k] = buf[4*k+3];
        }
        double d = now();
        t_pack += b - a;
        t_wire += c - b;
        t_unpack += d - c;
    }
    double total = now() - t0;
    if (rank == 0) {
        printf("np=%d n=%ld n4=%ld steps=%d\n", size, n, n4, steps);
        printf("pack   %8.4f s (%.1f %%)\n", t_pack, 100*t_pack/total);
        printf("wire   %8.4f s (%.1f %%)\n", t_wire, 100*t_wire/total);
        printf("unpack %8.4f s (%.1f %%)\n", t_unpack, 100*t_unpack/total);
        printf("total  %8.4f s\n", total);
        printf("per-step wire ms: %.4f\n", 1000*t_wire/steps);
    }
    free(buf); free(scratch);
    MPI_Finalize();
    return 0;
}