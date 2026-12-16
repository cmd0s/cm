/*

params.c - command line parameter evaluation

Copyright (C) 2009, 2010, 2021, 2022, 2023, 2024 Andreas Enge

This file is part of CM.

CM is free software; you can redistribute it and/or modify it under
the terms of the GNU General Public License as published by the
Free Software Foundation; either version 3 of the license, or (at your
option) any later version.

CM is distributed in the hope that it will be useful, but WITHOUT ANY
WARRANTY; without even the implied warranty of MERCHANTABILITY or
FITNESS FOR A PARTICULAR PURPOSE. See the GNU General Public License
for more details.

You should have received a copy of the GNU General Public License along
with CM; see the file COPYING. If not, write to the Free Software
Foundation, Inc., 59 Temple Place - Suite 330, Boston, MA 02111-1307, USA.
*/

#if !defined (__APPLE__) && !defined (_XOPEN_SOURCE)
#define _XOPEN_SOURCE 700
#endif

#include "params.h"
#include <sys/stat.h>
#include <unistd.h>
#ifdef __APPLE__
#include <mach-o/dyld.h>
#endif

/*****************************************************************************/

/* Use the actual executable even when launched via PATH or a symlink.
   Never search the working directory for data implicitly. */
static char *executable_path (void)
{
#if defined (__linux__)
   return realpath ("/proc/self/exe", NULL);
#elif defined (__APPLE__)
   uint32_t size = 0;
   char *path, *resolved;

   _NSGetExecutablePath (NULL, &size);
   if (!size || !(path = malloc (size)))
      return NULL;
   resolved = _NSGetExecutablePath (path, &size) == 0 ?
      realpath (path, NULL) : NULL;
   free (path);
   return resolved;
#else
   return NULL;
#endif
}

/*****************************************************************************/

/* Probe one table per family before starting a potentially long search.
   Return an absolute path, as the MPI coordinator sends it to the workers. */
static char *check_modpoldir (const char *candidate)
{
   static const char *const probes [] = {
      "af/af_0047.dat.gz", "df/df_0004.dat.gz", "mf/mf_0030.dat.gz"
   };
   char *dir = realpath (candidate, NULL);
   if (!dir)
      return NULL;
   for (size_t i = 0; i < sizeof (probes) / sizeof (probes [0]); i++) {
      struct stat st;
      size_t size = strlen (dir) + strlen (probes [i]) + 2;
      char *file = malloc (size);
      if (file)
         snprintf (file, size, "%s/%s", dir, probes [i]);
      bool readable = file && stat (file, &st) == 0 &&
         S_ISREG (st.st_mode) && access (file, R_OK) == 0;
      free (file);
      if (!readable) {
         free (dir);
         return NULL;
      }
   }
   return dir;
}

/*****************************************************************************/

char *cm_cli_modpoldir (bool verbose)
{
   const char *override = getenv ("CM_MODPOLDIR");
   char *dir = NULL;

   if (override) {
      dir = check_modpoldir (override);
      if (!dir)
         fprintf (stderr, "Invalid CM_MODPOLDIR='%s'.\n", override);
   }
   else {
      char *exe = executable_path ();
      if (exe) {
         const char suffix [] = "/../share/cm";
         char *slash = strrchr (exe, '/');
         if (slash) {
            *slash = '\0';
            size_t size = strlen (exe) + sizeof (suffix);
            char *path = malloc (size);
            if (path) {
               snprintf (path, size, "%s%s", exe, suffix);
               dir = check_modpoldir (path);
               free (path);
            }
         }
         free (exe);
      }
      /* Release bundles must not embed the build machine's prefix. */
#if defined (CM_MODPOLDIR) && !defined (CM_RELOCATABLE)
      if (!dir)
         dir = check_modpoldir (CM_MODPOLDIR);
#endif
   }
   if (!dir)
      fprintf (stderr, "Cannot find CM modular polynomials. Install share/cm "
         "alongside bin or set CM_MODPOLDIR to the directory containing "
         "the af, df and mf tables.\n");
   else if (verbose)
      printf ("CM_MODPOLDIR=%s\n", dir);
   return dir;
}

/*****************************************************************************/

static void print_d_options (void);
static void print_i_options (void);
static void print_n_options (void);
static void print_v_options (void);
static void print_p_options (void);
static void print_f_options (void);
static void print_g_options (void);
static void print_c_options (void);
static void print_t_options (void);
static void print_phase_options (void);
static void print_help (void);
static void print_help_ecpp (void);
static void print_help_ecpp_check (void);
static void print_libraries (void);

/*****************************************************************************/

static void print_d_options (void)
{
   printf ("-d followed by the absolute value of the discriminant "
      "is a required\n"
      "   parameter.\n");
}

/*****************************************************************************/

static void print_i_options (void)
{
   printf ("-i should be followed by one of the following selections:\n"
           "   'j', 'gamma2', 'gamma3', 'weber', 'doubleeta', "
           "'simpleeta',\n"
           "   'multieta' or 'atkin'\n");
}

/*****************************************************************************/

static void print_n_options (void)
{
   printf ("-n followed by a positive number to be proved prime is a "
      "required parameter.\n");
}

/*****************************************************************************/

static void print_v_options (void)
{
   printf ("-v enables verbose output.\n");
}

/*****************************************************************************/

static void print_p_options (void)
{
   printf ("-p enables printing of the certificate on screen.\n");
}

/*****************************************************************************/

static void print_f_options (void)
{
   printf ("-f followed by a file name for the certificate.\n");
}

/*****************************************************************************/

static void print_g_options (void)
{
   printf ("-g enables debug output.\n");
}

/*****************************************************************************/

static void print_t_options (void)
{
   printf ("-t trusts the number to be prime and disables the initial "
           "primality test.\n");
}

/*****************************************************************************/

static void print_c_options (void)
{
   printf ("-c enables checking of the certificate.\n");
}

/*****************************************************************************/

static void print_phase_options (void)
{
   printf ("-1 runs only the first phase (downrun) of ECPP.\n"
           "-2 runs only the second phase (CM) of ECPP, constructing the "
           "curves for a\n   potentially only partial certificate from "
           "the first phase.\n"
           "   These are mutually exclusive and require the option -f.\n");
}

/*****************************************************************************/

static void print_help (void)
{
   printf ("The following options are recognised: "
      "'-d', '-i', '-v', '-h'.\n"
      "-h prints this help.\n");
   print_d_options ();
   print_i_options ();
   print_v_options ();
}

/*****************************************************************************/

static void print_help_ecpp_check (void)
{
   printf ("The following options are recognised: "
      "'-f', '-h'.\n"
      "-h prints this help.\n");
   print_f_options ();
}

/*****************************************************************************/

static void print_help_ecpp (void)
{
   printf ("The following options are recognised: "
      "'-n', '-p', '-f', '-v', '-g', '-t', '-c', '-h'.\n"
      "-h prints this help.\n");
   print_n_options ();
   print_p_options ();
   print_f_options ();
   print_v_options ();
   print_g_options ();
   print_t_options ();
   print_c_options ();
   print_phase_options ();
}

/*****************************************************************************/

static void print_libraries (void)
{
   printf ("CM: include %s, lib %s\n", CM_VERSION_STRING, cm_get_version ());
   printf ("GMP: include %d.%d.%d, lib %s\n",
         __GNU_MP_VERSION, __GNU_MP_VERSION_MINOR, __GNU_MP_VERSION_PATCHLEVEL,
         gmp_version);
   printf ("MPFR: include %s, lib %s\n",
         MPFR_VERSION_STRING,
         mpfr_get_version ());
   printf ("MPC: include %s, lib %s\n", MPC_VERSION_STRING,
         mpc_get_version ());
   printf ("MPFRCX: include %s, lib %s\n", MPFRCX_VERSION_STRING,
         mpfrcx_get_version ());
   cm_pari_print_library ();
#ifdef HAVE_FLINT
   cm_flint_print_library ();
#endif
   fflush (stdout);
}

/*****************************************************************************/

void evaluate_parameters (int argc, char* argv [], int_cl_t *d,
   char *invariant, bool *verbose)
   /* The function determines the parameter values and consequently sets
      the discriminant d, the type of class invariant and the verbose
      parameter. */
{
   int opt;
   char *invariant_string = NULL;

   *d = 0;
   *invariant = CM_INVARIANT_NONE;
   *verbose = false;

   while ((opt = getopt (argc, argv, "hd:i:v")) != -1) {
      switch (opt) {
         case 'v':
            *verbose = true;
            break;
         case 'd':
            *d = - atoll (optarg);
            if (*d >= 0 || (*d % 4 != 0 && (*d - 1) % 4 != 0)) {
               printf ("d = %"PRIicl" is not a negative quadratic "
                  "discriminant\n", *d);
               exit (1);
            }
            break;
         case 'i':
            invariant_string = optarg;
            if      (!strcmp (invariant_string, "j"))
               *invariant = CM_INVARIANT_J;
            else if (!strcmp (invariant_string, "gamma2"))
               *invariant = CM_INVARIANT_GAMMA2;
            else if (!strcmp (invariant_string, "gamma3"))
               *invariant = CM_INVARIANT_GAMMA3;
            else if (!strcmp (invariant_string, "weber"))
               *invariant = CM_INVARIANT_WEBER;
            else if (!strcmp (invariant_string, "doubleeta"))
               *invariant = CM_INVARIANT_DOUBLEETA;
            else if (!strcmp (invariant_string, "simpleeta"))
               *invariant = CM_INVARIANT_SIMPLEETA;
            else if (!strcmp (invariant_string, "multieta"))
               *invariant = CM_INVARIANT_MULTIETA;
            else if (!strcmp (invariant_string, "atkin"))
               *invariant = CM_INVARIANT_ATKIN;
            else {
               printf ("You specified the option '-i' followed by '%s'.\n",
                  invariant_string);
               print_i_options ();
               exit (1);
            }
            break;
         case 'h':
            print_help ();
            exit (0);
         case '?':
            if (optopt == 'i')
               print_i_options ();
            else if (optopt == 'd')
               print_d_options ();
            else if (isprint (optopt)) {
               printf ("Unknown option '-%c'.\n", optopt);
               print_help ();
            }
            else {
               printf ("Unknown option with character code %i.\n", optopt);
               print_help ();
            }
            exit (1);
         default:
            /* Should not occur. */
            exit (1);
      }
   }

   if (*d == 0) {
      print_d_options ();
      exit (1);
   }

   if (*verbose)
      print_libraries ();
}

/*****************************************************************************/

void evaluate_parameters_ecpp (int argc, char* argv [], mpz_ptr n,
   bool *print, char **filename, bool *verbose, bool *debug,
   bool *trust, bool *check, int *phases)
   /* Since ECPP requires different parameter types, the easiest solution
      appears to be a separate function, albeit with a lot of copy and
      paste. */
{
   int opt;

   mpz_set_ui (n, 0ul);
   *print = false;
   *verbose = false;
   *debug = false;
   *check = false;
   *trust = false;
   *phases = 0;
   *filename = NULL;

   while ((opt = getopt (argc, argv, "hn:pf:gvtc12")) != -1) {
      switch (opt) {
         case 'v':
            *verbose = true;
            break;
         case 'p':
            *print = true;
            break;
         case 'g':
            *verbose = true;
            *debug = true;
            break;
         case 't':
            *trust = true;
            break;
         case 'c':
            *check = true;
            break;
         case 'f':
            if (optarg == NULL || optarg [0] == '-') {
               print_f_options ();
               exit (1);
            }
            else
               *filename = optarg;
            break;
         case '1':
            if (*phases == 2) {
               print_phase_options ();
               exit (1);
            }
            else
               *phases = 1;
            break;
         case '2':
            if (*phases == 1) {
               print_phase_options ();
               exit (1);
            }
            else
               *phases = 2;
            break;
         case 'n':
            if (!cm_pari_eval_int (n, optarg) || mpz_cmp_si (n, 0ul) <= 0) {
               print_n_options ();
               exit (1);
            }
            break;
         case 'h':
            print_help_ecpp ();
            exit (0);
         case '?':
            if (optopt == 'n')
               print_n_options ();
            else if (isprint (optopt)) {
               printf ("Unknown option '-%c'.\n", optopt);
               print_help_ecpp ();
            }
            else {
               printf ("Unknown option with character code %i.\n", optopt);
               print_help_ecpp ();
            }
            exit (1);
         default:
            /* Should not occur. */
            exit (1);
      }
   }
   if (*phases != 0 && *filename == NULL) {
      print_f_options ();
      print_phase_options ();
      exit (1);
   }
   if (!mpz_cmp_ui (n, 0)) {
      print_n_options ();
      exit (1);
   }

   if (*verbose)
      print_libraries ();
}

/*****************************************************************************/

void evaluate_parameters_ecpp_check (int argc, char* argv [],
   char **filename)
   /* And yet another version for the little program that checks ECPP
      certificates stored in a file. */
{
   int opt;

   *filename = NULL;

   while ((opt = getopt (argc, argv, "hf:")) != -1) {
      switch (opt) {
         case 'f':
            if (optarg == NULL || optarg [0] == '-') {
               print_f_options ();
               exit (1);
            }
            else
               *filename = optarg;
            break;
         case 'h':
            print_help_ecpp_check ();
            exit (0);
         case '?':
            if (isprint (optopt)) {
               printf ("Unknown option '-%c'.\n", optopt);
               print_help_ecpp_check ();
            }
            else {
               printf ("Unknown option with character code %i.\n", optopt);
               print_help_ecpp_check ();
            }
            exit (1);
         default:
            /* Should not occur. */
            exit (1);
      }
   }
   if (*filename == NULL) {
      print_f_options ();
      exit (1);
   }

   print_libraries ();
}

/*****************************************************************************/
