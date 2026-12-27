/* MPI rates for the messages of a CQL3D time step on this machine.
   mpicc -O3 bcast.c -o bcast; mpirun -np N ./bcast [MB per array, default 40]
   bcast: one array from rank 0 to all, as in CMPIINSERT_BCAST_COLL_COEFFS.
   gather: each rank sends its part to rank 0, as in send_data.
   allgatherv: every rank gets every part directly, without rank 0 in between. */
#include <mpi.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
int main(int c, char **v) {
  int r, p; MPI_Init(&c, &v); MPI_Comm_rank(MPI_COMM_WORLD, &r); MPI_Comm_size(MPI_COMM_WORLD, &p);
  double mb = c > 1 ? atof(v[1]) : 40; long n = mb*1e6/8/p*p; int part = n/p;
  double *a = malloc(n*8), *b = malloc(n*8), t[3]; for (long i = 0; i < n; i++) a[i] = b[i] = i;
  for (int k = 0; k < 3; k++) {
    MPI_Barrier(MPI_COMM_WORLD); double t0 = MPI_Wtime(); int rep = 5;
    for (int i = 0; i < rep; i++) {
      if (k == 0) MPI_Bcast(a, n, MPI_DOUBLE, 0, MPI_COMM_WORLD);
      if (k == 1) MPI_Gather(a, part, MPI_DOUBLE, b, part, MPI_DOUBLE, 0, MPI_COMM_WORLD);
      if (k == 2) MPI_Allgather(a, part, MPI_DOUBLE, b, part, MPI_DOUBLE, MPI_COMM_WORLD);
    }
    MPI_Barrier(MPI_COMM_WORLD); t[k] = (MPI_Wtime() - t0)/rep;
  }
  if (!r) printf("np %2d, %.0f MB: bcast %.2f GB/s, gather %.2f GB/s, allgather %.2f GB/s\n", p, n*8e-6, n*8e-9/t[0], n*8e-9/t[1], n*8e-9/t[2]);
  MPI_Finalize(); return 0;
}
