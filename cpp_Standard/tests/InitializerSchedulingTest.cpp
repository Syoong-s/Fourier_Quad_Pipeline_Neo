#include "general/MPIScheduler.hpp"

#include <iostream>
#include <vector>

// ==========================================
// Function: Verify the MPI queue used for Science exposure scheduling
// Method: Check single-rank fallback, idle workers, repeated invocations, and
//         exactly-once completion with rank zero dedicated to dispatch.
// ==========================================
int main(int argc, char** argv) {
    MPIScheduler::init(argc, argv);
    const auto& mpi = MPIScheduler::state;
    for (int jobs : {1, 0, 12, 1}) {
        std::vector<int> local_jobs(jobs, 0);
        MPIScheduler::distribute(jobs, [&](int job) {
            if (job < 1 || job > jobs || (mpi.size > 1 && mpi.rank == 0)) {
                std::cerr << "Invalid assigned job " << job << " on rank " << mpi.rank << '\n';
                MPI_Abort(mpi.communicator, 1);
            }
            ++local_jobs[job - 1];
        }, "initializer scheduling regression");
        std::vector<int> global_jobs(jobs, 0);
        MPI_Allreduce(local_jobs.data(), global_jobs.data(), jobs, MPI_INT, MPI_SUM,
                      mpi.communicator);
        for (int count : global_jobs) {
            if (count != 1) {
                std::cerr << "Scheduler did not execute each job exactly once\n";
                MPI_Abort(mpi.communicator, 1);
            }
        }
    }
    if (mpi.rank == 0) std::cout << "Initializer scheduling tests passed\n";
    MPIScheduler::finalize();
    return 0;
}
