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
    // Function: Dynamically distribute one-based jobs to the worker ranks
    // Method: Reply to every request, and drain one stop reply per worker
    //         before synchronizing, including workers that received no jobs.
    // ==========================================
    void distribute(int num_jobs, const std::function<void(int)>& job_func, const std::string& message) {
        if (state.size <= 1) {
            for (int assigned = 0; assigned < num_jobs; ++assigned) {
                job_func(assigned + 1);
            }
            return;
        }

        MPI_Barrier(state.communicator);
        if (state.rank == 0) {
            int assigned = 0;
            int completed = 0;
            int workers_remaining = state.size - 1;
            while (workers_remaining > 0) {
                int finished_job = 0;
                MPI_Status worker;
                MPI_Recv(&finished_job, 1, MPI_INT, MPI_ANY_SOURCE, 0,
                         state.communicator, &worker);
                if (finished_job > 0) ++completed;
                const int job = assigned < num_jobs ? ++assigned : 0;
                MPI_Send(&job, 1, MPI_INT, worker.MPI_SOURCE, 0, state.communicator);
                if (job == 0) {
                    --workers_remaining;
                } else if (job % 100 == 0) {
                    std::cout << "Master: Process " << worker.MPI_SOURCE << " assigned job " << job
                              << ", remaining jobs to complete: " << num_jobs - completed
                              << " (" << message << ")" << std::endl;
                }
            }
            std::cout << "Master: Completed " << completed << " jobs (" << message << ")" << std::endl;
        } else {
            int job = 0;
            while (true) {
                MPI_Send(&job, 1, MPI_INT, 0, 0, state.communicator);
                MPI_Recv(&job, 1, MPI_INT, 0, 0, state.communicator, MPI_STATUS_IGNORE);
                if (job == 0) break;
                job_func(job);
            }
        }
        MPI_Barrier(state.communicator);
    }

    void forcecov(int ppn, int work_pn, int num_jobs, const std::function<void(int, int)>& job_func, const std::string& message, int nexpo) {
        if (state.size <= 1) {
            for (int i = 1; i <= num_jobs; ++i) {
                job_func(i, nexpo);
            }
            return;
        }

        MPI_Barrier(state.communicator);
        
        // Throttling mechanism: only a subset of processes per node are active workers
        int complete = 1;
        int id_innode = state.rank % ppn;
        if (id_innode > 0 && id_innode <= work_pn) {
            complete = 0;
        }
        if (state.rank == 0) {
            complete = 0; // Master is active to coordinate
        }

        int i = 0;
        int j = 0;
        if (state.rank == 0) {
            i = 1;
            j = num_jobs;
        }

        while (complete == 0) {
            if (state.rank != 0) {
                MPI_Send(&i, 1, MPI_INT, 0, 0, state.communicator);
                MPI_Recv(&i, 1, MPI_INT, 0, 0, state.communicator, MPI_STATUS_IGNORE);
                if (i == 0) {
                    complete = 1;
                } else {
                    job_func(i, nexpo);
                }
            } else {
                int k = 0;
                MPI_Status status;
                MPI_Recv(&k, 1, MPI_INT, MPI_ANY_SOURCE, MPI_ANY_TAG, state.communicator, &status);
                int source = status.MPI_SOURCE;
                int tag = status.MPI_TAG;
                
                MPI_Send(&i, 1, MPI_INT, source, tag, state.communicator);
                if (k > 0) {
                    j--;
                }
                
                if (i != 0) {
                    i++;
                    if (i % 100 == 1) {
                        std::cout << "Master (forcecov): Process " << source << " assigned job " << i 
                                  << ", remaining jobs to complete: " << j << " (" << message << ")" << std::endl;
                        std::cout.flush();
                    }
                }
                
                if (i > num_jobs) {
                    i = 0;
                }
                
                if (j == 0) {
                    complete = 1;
                    std::cout << "Master (forcecov): Process " << source << " assigned job " << i 
                              << ", remaining jobs to complete: " << j << " (" << message << ")" << std::endl;
                    std::cout.flush();
                }
            }
        }
        MPI_Barrier(state.communicator);
    }
}
