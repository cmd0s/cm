/* Test the ECPP dispatcher with out-of-order worker replies, without MPI.
   SPDX-License-Identifier: GPL-3.0-or-later */

#undef NDEBUG
#include <assert.h>
#include <stdbool.h>
#include <stdio.h>

enum { WORKERS = 4, CANDIDATES = 10 };
typedef int mpz_t [1];
typedef struct { int MPI_SOURCE; } MPI_Status;
enum { MPI_INT, MPI_ANY_SOURCE, MPI_ANY_TAG, MPI_COMM_WORLD };

static int queue [WORKERS], idle, task [WORKERS + 1], sent, received;
static int first, second;
static bool found;

static int cm_mpi_queue_pop (void)
{
   return idle ? queue [--idle] : -1;
}

static void cm_mpi_queue_push (int rank)
{
   assert (idle < WORKERS && task [rank] == -1);
   queue [idle++] = rank;
}

static void cm_mpi_submit_is_prime (int rank, int job, const int *value)
{
   assert (rank >= 1 && rank <= WORKERS && task [rank] == -1);
   assert (!found && job == sent && *value == 100 + job);
   task [rank] = job;
   sent++;
}

/* Finish the newest test first, leaving earlier jobs in flight. */
static void MPI_Recv (int *job, int count, int type, int source, int tag,
   int comm, MPI_Status *status)
{
   int rank;
   assert (count == 1 && type == MPI_INT && source == MPI_ANY_SOURCE);
   assert (tag == MPI_ANY_TAG && comm == MPI_COMM_WORLD);
   *job = -1;
   for (rank = 1; rank <= WORKERS; rank++)
      if (task [rank] > *job) {
         *job = task [rank];
         status->MPI_SOURCE = rank;
      }
   assert (*job >= 0);
}

static bool cm_mpi_get_is_prime (int rank, double *elapsed)
{
   int job = task [rank];
   bool success = job == first || job == second;
   assert (job >= 0);
   task [rank] = -1;
   *elapsed = 1.0;
   received++;
   found |= success;
   return success;
}

static double MPI_Wtime (void) { return 0; }
static int mpz_sizeinbase (int *n, int base)
{
   assert (*n >= 100 && base == 2);
   return 7;
}

#include "../lib/cm-prp-dispatch.h"

static void run (bool dynamic, int workers, int no, int a, int b, int expected)
{
   mpz_t values [CANDIDATES], *c [CANDIDATES];
   int i, best, counter, mask = 0;
   double elapsed = 3.0;

   sent = received = idle = 0;
   first = a;
   second = b;
   found = false;
   for (i = 1; i <= WORKERS; i++)
      task [i] = -1;
   for (i = 1; i <= workers; i++)
      cm_mpi_queue_push (i);
   for (i = 0; i < no; i++) {
      values [i][0] = 100 + i;
      c [i] = &values [i];
   }
   best = cm_prp_dispatch (c, no, dynamic, &counter, &elapsed, 0);
   assert (best == (a < 0 ? no : a));
   assert (sent == expected && received == sent && counter == sent);
   assert (elapsed == 3.0 + sent && idle == workers);
   while (idle)
      mask |= 1 << (cm_mpi_queue_pop () - 1);
   assert (mask == (1 << workers) - 1);
}

int main (void)
{
   int mode;
   for (mode = 0; mode <= 1; mode++) {
      run (mode, 4, 0, -1, -1, 0);
      run (mode, 1, 3, 1, -1, 2);
      run (mode, 4, 2, 0, 1, 2);
      run (mode, 4, 8, -1, -1, 8);
      /* Only the last candidate passes in the short final batch. */
      run (mode, 4, 10, 9, -1, 10);
      /* Dynamic mode finds 4 before 1. Both must choose 1. */
      run (mode, 4, 10, 1, 4, mode ? 5 : 4);
   }
   return 0;
}
