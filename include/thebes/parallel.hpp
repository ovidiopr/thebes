#pragma once

namespace thebes {

// Threads used by every parallel loop of the library, in calls from any thread; n <= 0 means all processors.
// No effect without OpenMP.
void set_num_threads(int n);

// Threads that the next parallel loop will use (1 without OpenMP)
int thread_count();

}  // namespace thebes
