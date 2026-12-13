/* Ordered probable-prime tests for the ECPP downrun.
   SPDX-License-Identifier: GPL-3.0-or-later */

#ifndef CM_PRP_DISPATCH_H
#define CM_PRP_DISPATCH_H

/* All workers are idle on entry. Return the first successful position
   in the sorted array c, or no if all tests fail. A worker echoes the
   absolute position, even for the last, possibly incomplete batch. */
static int cm_prp_dispatch (mpz_t **c, int no, bool dynamic, int *counter,
   double *elapsed)
{
   MPI_Status status;
   int rank, job, next = 0, pending = 0, best = no;
   double t_worker;

   while (next < best || pending > 0) {
      while (next < best && (rank = cm_mpi_queue_pop ()) != -1) {
         cm_mpi_submit_is_prime (rank, next, c [next][0]);
         next++;
         pending++;
      }

      /* By default wait for the whole batch. In dynamic mode refill each
         free slot immediately. Once a test succeeds, stop submitting, but
         drain all replies since a smaller candidate may still succeed. */
      do {
         MPI_Recv (&job, 1, MPI_INT, MPI_ANY_SOURCE, MPI_ANY_TAG,
            MPI_COMM_WORLD, &status);
         rank = status.MPI_SOURCE;
         if (cm_mpi_get_is_prime (rank, &t_worker) && job < best)
            best = job;
         *elapsed += t_worker;
         cm_mpi_queue_push (rank);
         pending--;
      } while (!dynamic && pending > 0);
   }
   *counter = next;
   return best;
}

#endif
