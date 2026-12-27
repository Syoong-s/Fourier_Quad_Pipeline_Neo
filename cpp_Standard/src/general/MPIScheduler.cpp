#include "general/MPIScheduler.hpp"
#include <iostream>
#include <algorithm>

namespace MPIScheduler {
    State state;

    void init(int& argc, char**& argv) {
        MPI_Init(&argc, &argv);
        state.communicator = MPI_COMM_WORLD;
        MPI_Comm_rank(state.communicator, &state.rank);
        MPI_Comm_size(state.communicator, &state.size);
    }

    void finalize() {
        MPI_Finalize();
    }

    void barrier() {
        MPI_Barrier(state.communicator);
    }

    // ==========================================
    // Function: Dispatch one-based jobs to a fixed set of worker ranks
    // Method: A request acknowledges the previous job. Always reply to each
    //         active worker with a stop, even when the last job finishes before
    //         a slow worker makes its first request.
    // ==========================================
    static void dispatch(int num_jobs, const std::function<void(int)>& job_func,
                         const std::string& message, bool active, int worker_count) {
        if (worker_count == 0) {
            // A singleton or a throttled layout without workers runs locally.
            if (state.rank == 0) {
                for (int i = 0; i < num_jobs; ++i) job_func(i + 1);
            }
            if (state.size > 1) barrier();
            return;
        }
        barrier();
        if (state.rank == 0) {
            int assigned = 0;
            int completed = 0;
            while (worker_count > 0) {
                int finished_job = 0;
                MPI_Status worker;
                MPI_Recv(&finished_job, 1, MPI_INT, MPI_ANY_SOURCE, 0,
                         state.communicator, &worker);
                if (finished_job > 0) ++completed;
                const int job = assigned < num_jobs ? ++assigned : 0;
                MPI_Send(&job, 1, MPI_INT, worker.MPI_SOURCE, 0, state.communicator);
                if (job == 0) {
                    --worker_count;
                } else if (job % 100 == 0) {
                    std::cout << "Master: Process " << worker.MPI_SOURCE << " assigned job " << job
                              << ", remaining jobs to complete: " << num_jobs - completed
                              << " (" << message << ")" << std::endl;
                }
            }
            std::cout << "Master: Completed " << completed << " jobs (" << message << ")" << std::endl;
        } else if (active) {
            int job = 0;
            while (true) {
                MPI_Send(&job, 1, MPI_INT, 0, 0, state.communicator);
                MPI_Recv(&job, 1, MPI_INT, 0, 0, state.communicator, MPI_STATUS_IGNORE);
                if (job == 0) break;
                job_func(job);
            }
        }
        barrier();
    }

    // ==========================================
    // Function: Schedule the ordinary exposure sequence
    // Method: Activate every rank except the manager for multi-rank jobs.
    // ==========================================
    void distribute(int num_jobs, const std::function<void(int)>& job_func,
                    const std::string& message) {
        dispatch(num_jobs, job_func, message, state.rank != 0, state.size - 1);
    }

    // ==========================================
    // Function: Limit the concurrent PCA fits per rank group
    // Method: Count eligible ranks in complete and partial groups with the
    //         same rule as the workers. Group offset zero stays inactive.
    // ==========================================
    void forcecov(int ppn, int work_pn, int num_jobs,
                  const std::function<void(int, int)>& job_func,
                  const std::string& message, int nexpo) {
        const int group = std::max(1, ppn);
        const int limit = std::clamp(work_pn, 0, group - 1);
        const int offset = state.rank % group;
        const int tail = std::max(0, state.size % group - 1);
        const int workers = (state.size / group) * limit + std::min(tail, limit);
        dispatch(num_jobs, [&](int job) { job_func(job, nexpo); }, message,
                 offset > 0 && offset <= limit, workers);
    }
}
