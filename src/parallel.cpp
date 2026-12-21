#include "thebes/parallel.hpp"

#include <atomic>

#ifdef THEBES_HAVE_OPENMP
#include <omp.h>
#endif

namespace thebes {

namespace {
// Stored globally and applied with num_threads() in each loop: omp_set_num_threads affects only the thread that calls it
std::atomic<int> g_threads{0};
}  // namespace

void set_num_threads(int n) { g_threads.store(n > 0 ? n : 0); }

int thread_count() {
#ifdef THEBES_HAVE_OPENMP
  const int n = g_threads.load();
  return n > 0 ? n : omp_get_num_procs();
#else
  return 1;
#endif
}

}  // namespace thebes
