#include "process_fd/FDMeasurement.hpp"
#include "FDConfig.hpp"
#include "process_fd/QuadraticFitting.hpp"
#include "process_fd/SignHistogram.hpp"
#include "general/MPIScheduler.hpp"
#include "general/NumericalRecipes.hpp"

#include <mpi.h>

#include <algorithm>
#include <array>
#include <limits>
#include <cmath>
#include <iostream>
#include <vector>

namespace fc = FDConfig;

FDMeasurement::FDMeasurement() : xbin_(fc::NMAX, 0.0) {}

// ==========================================
// Function: statis
// Method:
//   SWSE mode (3): c = 2*sum(y*ww)/sum(ww), dc = 0  (ratio estimator)
//   PDF  mode: equal-probability binning -> chi2 sign test scan ->
//              quadratic fitting -> c_best, sigma = 1/sqrt(2*|a1|)
// ==========================================
void FDMeasurement::statis(int n, long long nt, const float* x, const float* de,
                            int nbin, float& c, float& dc) {
    const int rank = MPIScheduler::state.rank;
    const int num_procs = MPIScheduler::state.size;
    const MPI_Comm communicator = MPIScheduler::state.communicator;
    if (nt == 0) {
        c = dc = 0.0f;
        return;
    }
    if constexpr (fc::FD_USE_PDF_STATIS) {
        // ---- PDF statis (Mode 1 & 2): chi2 sign test + quadratic fitting ----
        std::fill(xbin_.begin(), xbin_.end(), 0.0);

        // Every source contributes to the balance, even on a rank with too
        // few rows to seed quantiles. In singleton mode rank 0 owns all data.
        int effnode = n < nbin + 1 ? 1 : 0;
        std::vector<float> xx(n);
        for (int i = 0; i < n; ++i) xx[i] = std::fabs(x[i]);
        std::sort(xx.begin(), xx.end());
        if (!effnode) {
            const int dn = n / (nbin + 1);
            for (int i = 0; i < nbin; ++i)
                xbin_[i] = xx[dn * (i + 1) - 1];
        }
        std::vector<float> xbin_tmp(fc::NMAX, 0.0);
        MPI_Reduce(xbin_.data(), xbin_tmp.data(), fc::NMAX, MPI_FLOAT,
                   MPI_SUM, 0, communicator);
        int effnodet = 0;
        MPI_Reduce(&effnode, &effnodet, 1, MPI_INT, MPI_SUM, 0, communicator);
        if (rank == 0) {
            int eff = num_procs - effnodet;
            if (eff > 0)
                for (int i = 0; i < fc::NMAX; ++i)
                    xbin_[i] = xbin_tmp[i] / float(eff);
        }
        MPI_Bcast(xbin_.data(), fc::NMAX, MPI_FLOAT, 0, communicator);

        // Boundary iteration for balance
        for (int i = 0; i < nbin; ++i) {
            float vc = sourceAccumulate(n, nt, xx.data(), i, nbin);
            if (std::fabs(vc) < 0.03) continue;
            float xb1, xb2;
            if (nbin == 1) {
                xb1 = xbin_[i] * 0.5f;
                xb2 = xbin_[i] * 1.5f;
            } else if (vc > 0.0) {
                if (i - 1 < 0) xb1 = xbin_[i] * 1.5 - xbin_[i + 1] * 0.5;
                else xb1 = (xbin_[i] + xbin_[i - 1]) * 0.5;
                xb2 = xbin_[i];
            } else {
                xb1 = xbin_[i];
                if (i + 1 >= nbin) xb2 = xbin_[i] * 1.5 - xbin_[i - 1] * 0.5;
                else xb2 = (xbin_[i] + xbin_[i + 1]) * 0.5;
            }
            int change = 1, iter_count = 0;
            while (change == 1) {
                iter_count++;
                if (iter_count > 20) break;
                change = 0;
                xbin_[i] = xb1;
                float v1 = sourceAccumulate(n, nt, xx.data(), i, nbin);
                if (std::fabs(v1) < 0.03) break;
                xbin_[i] = xb2;
                float v2 = sourceAccumulate(n, nt, xx.data(), i, nbin);
                if (std::fabs(v2) < 0.03) break;
                change = 1;
                if (v1 * v2 < 0.0) {
                    if (std::fabs(v1) > std::fabs(v2)) xb1 = xb1 * 0.75 + xb2 * 0.25;
                    else xb2 = xb2 * 0.75 + xb1 * 0.25;
                } else {
                    if (v1 > 0.0) {
                        float tmp = xb1;
                        xb1 = xb1 * 2.0 - xb2;
                        xb2 = tmp * 1.3 - xb2 * 0.3;
                    } else {
                        float tmp = xb2;
                        xb2 = xb2 * 2.0 - xb1;
                        xb1 = tmp * 1.3 - xb1 * 0.3;
                    }
                }
            }
        }

        // Coarse chi2 scan to narrow [c1, c2]
        c = 0.0; dc = 0.2;
        float c1 = c - dc, c2 = c + dc;
        int change = 1;
        float thresh = 20.0;
        while (change == 1) {
            change = 0;
            float cc = (c1 + c2) * 0.5;
            const float trials[] = {(c1 + cc) * 0.5f, (c2 + cc) * 0.5f, cc};
            float values[3];
            chi2Scan(n, nt, x, de, nbin, trials, 3, values);
            if (values[0] > values[2] + thresh && trials[0] != c1) {
                c1 = trials[0];
                change = 1;
            }
            if (values[1] > values[2] + thresh && trials[1] != c2) {
                c2 = trials[1];
                change = 1;
            }
        }

        // Fine grid + quadratic fitting
        dc = (c2 - c1) / float(fc::NMAX - 1);
        std::array<float, fc::NMAX> trials, scores;
        for (int i = 0; i < fc::NMAX; ++i) trials[i] = c1 + i * dc;
        chi2Scan(n, nt, x, de, nbin, trials.data(), fc::NMAX, scores.data());
        std::vector<float> cdata(2 * fc::NMAX);
        for (int i = 0; i < fc::NMAX; ++i) {
            cdata[2 * i] = trials[i];
            cdata[2 * i + 1] = scores[i];
        }
        std::vector<float> a(3, 0.0);
        QuadraticFitting::fit(fc::NMAX, cdata, a);
        if (std::fabs(a[0]) > 1e-30) {
            c = -a[1] / (2.0f * a[0]);
            dc = 1.0f / std::sqrt(2.0f * std::fabs(a[0]));
        } else {
            c = 0.0;
            dc = 0.0;
        }
        MPI_Barrier(communicator);
    } else {
        // ---- SWSE statis (Mode 3): simple ratio estimator ----
        float nume_loc = 0.0, deno_loc = 0.0;
        for (int i = 0; i < n; ++i) {
            nume_loc += x[i];
            deno_loc += de[i];
        }
        float nume_all = 0.0, deno_all = 0.0;
        MPI_Allreduce(&nume_loc, &nume_all, 1, MPI_FLOAT, MPI_SUM, communicator);
        MPI_Allreduce(&deno_loc, &deno_all, 1, MPI_FLOAT, MPI_SUM, communicator);
        c = (deno_all != 0.0) ? 2.0f * nume_all / deno_all : 0.0f;
        dc = 0.0;
        MPI_Barrier(communicator);
    }
}

// ==========================================
// Function: Evaluate the sign test for a batch of independent trial shears
// Method: Accumulate signed and total counts in the original source order.
//         Float sums of integers are exact up to 2^24. Use the original
//         individual reduction layout above that bound to preserve rounding.
// ==========================================
void FDMeasurement::chi2Scan(int n, long long nt, const float* x, const float* de,
                             int nbin, const float* trials, int count, float* results) {
    const auto& mpi = MPIScheduler::state;
    const int bins = nbin + 1;
    const bool exact = nt <= FDHistogram::exactFloatCount;
    const bool fourBins = bins == 4 && n <= FDHistogram::exactFloatCount
        && std::isfinite(xbin_[0]) && std::isfinite(xbin_[1]) && std::isfinite(xbin_[2]);
    const int stride = exact ? bins : fc::NMAX;
    std::vector<float> hist(2 * stride * count, 0.0f);
    for (int k = 0; k < count; ++k) {
        float* diff = hist.data() + 2 * stride * k;
        float* summ = diff + stride;
        const float c = trials[k];
        if (fourBins) {
            FDHistogram::countFourBins(n, x, de, c, xbin_.data(), diff, summ);
            continue;
        }
        for (int i = 0; i < n; ++i) {
            const float y = x[i] - c * de[i];
            const float abs_y = std::fabs(y);
            int ibin = 0;
            if (abs_y > xbin_[nbin - 1]) ibin = nbin;
            else while (ibin < nbin - 1 && abs_y > xbin_[ibin]) ++ibin;
            summ[ibin] += 1.0f;
            if (y > 0) diff[ibin] += 1.0f;
            if (y < 0) diff[ibin] -= 1.0f;
        }
    }
    if (exact) {
        MPI_Allreduce(MPI_IN_PLACE, hist.data(), static_cast<int>(hist.size()),
                      MPI_FLOAT, MPI_SUM, mpi.communicator);
    } else {
        std::array<float, fc::NMAX> reduced;
        for (int k = 0; k < 2 * count; ++k) {
            float* part = hist.data() + k * stride;
            MPI_Reduce(part, reduced.data(), stride, MPI_FLOAT, MPI_SUM, 0, mpi.communicator);
            if (mpi.rank == 0) std::copy_n(reduced.data(), bins, part);
        }
    }
    if (exact || mpi.rank == 0) {
        for (int k = 0; k < count; ++k) {
            const float* diff = hist.data() + 2 * stride * k;
            const float* summ = diff + stride;
            float value = 0.0f;
            for (int b = 0; b < bins; ++b) {
                if (summ[b] > 0.0f) value += diff[b] * diff[b] / (2.0f * summ[b]);
            }
            results[k] = value;
        }
    }
    if (!exact) MPI_Bcast(results, count, MPI_FLOAT, 0, mpi.communicator);
}

// ==========================================
// Function: Count rows in a trial equal-probability interval
// Method: Search the sorted absolute values with the original inclusive upper
//         edge. A trial may cross other edges, so retain the overflow check
//         and the maximum of all preceding edges.
// ==========================================
float FDMeasurement::sourceAccumulate(int n, long long ntot, const float* x,
                                       int sbin, int nbin) {
    long long local = 0, total = 0;
    if (n > 0) {
        const float high = std::min(xbin_[sbin], xbin_[nbin - 1]);
        const auto end = std::upper_bound(x, x + n, high);
        const auto start = sbin == 0 ? x :
            std::upper_bound(x, end, *std::max_element(xbin_.begin(), xbin_.begin() + sbin));
        local = end - start;
    }
    MPI_Allreduce(&local, &total, 1, MPI_LONG_LONG_INT, MPI_SUM, MPIScheduler::state.communicator);
    return float(total) / float(ntot) - 1.0f / float(nbin + 1);
}

// ==========================================
// Function: plotComparison
// Method: Spatial bin by field distortion, then per bin:
//   Jack: jackknife resampling -> c from ratio, sigma from jackknife variance
//   PDF:  single statis call -> c from chi2 fitting, sigma = 1/sqrt(2|a1|)
// ==========================================
void FDMeasurement::plotComparison(int n, int nbin,
                                    const std::vector<float>& x,
                                    const std::vector<float>& y,
                                    const std::vector<float>& de,
                                    const std::vector<int>& labels,
                                    int nb, int njack,
                                    std::vector<float>& arr) {
    const int rank = MPIScheduler::state.rank;
    const MPI_Comm communicator = MPIScheduler::state.communicator;
    float xmin = -float(fc::gf_lim);
    float xmax = float(fc::gf_lim);
    float dx = (xmax - xmin) / float(nb);

    // Preserve the input order and the original float boundaries. Keep
    // temporary storage proportional to the most populated local spatial bin.
    std::vector<float> yy, dd;
    std::vector<int> lbl;
    for (int i = 0; i < nb; ++i) {
        arr[i * 4 + 0] = xmin + dx * (i + 0.5);
        yy.clear();
        dd.clear();
        lbl.clear();
        const float lo = xmin + dx * i, hi = xmin + dx * (i + 1);
        for (int j = 0; j < n; ++j) {
            if (x[j] >= lo && x[j] < hi) {
                yy.push_back(y[j]);
                dd.push_back(de[j]);
                if constexpr (fc::FD_USE_JACKKNIFE) lbl.push_back(labels[j]);
            }
        }
        const int is = static_cast<int>(yy.size());
        long long local = is, ntot = 0;
        MPI_Allreduce(&local, &ntot, 1, MPI_LONG_LONG_INT, MPI_SUM, communicator);

        if constexpr (!fc::FD_USE_JACKKNIFE) {
            // ---- Mode 1 (PDF_SIGMA): single statis call, c and sigma from PDF ----
            float c = 0.0, dc = 0.0;
            statis(is, ntot, yy.data(), dd.data(), nbin - 1, c, dc);
            arr[i * 4 + 1] = c;    // c_best
            arr[i * 4 + 2] = dc;   // sigma (PDF)
        } else {
            // ---- Mode 2 & 3: jackknife resampling for sigma ----
            std::vector<float> yy_jk(is), dd_jk(is);
            std::vector<float> gg_jk(njack, 0.0);
            std::vector<float> w_jk(njack, 0.0);

            // One collective determines every leave-one-out size. Empty
            // regions never enter the variance and need no repeat fit.
            std::vector<long long> excluded(njack, 0);
            for (int label : lbl) {
                if (label >= 0 && label < njack) ++excluded[label];
            }
            MPI_Allreduce(MPI_IN_PLACE, excluded.data(), njack, MPI_LONG_LONG_INT,
                          MPI_SUM, communicator);
            for (int ijack = 0; ijack < njack; ++ijack) {
                if (excluded[ijack] == 0) continue;
                int igal_jk = 0;
                for (int igal = 0; igal < is; ++igal) {
                    if (lbl[igal] == ijack) continue;  // leave-one-out
                    yy_jk[igal_jk] = yy[igal];
                    dd_jk[igal_jk] = dd[igal];
                    igal_jk++;
                }
                float ggpt = 0.0, sspt = 0.0;
                const long long ntot_jk = ntot - excluded[ijack];
                statis(igal_jk, ntot_jk, yy_jk.data(), dd_jk.data(),
                       fc::FD_USE_PDF_STATIS ? (nbin - 1) : 0, ggpt, sspt);
                gg_jk[ijack] = ggpt;
                w_jk[ijack] = float(excluded[ijack]);
            }

            // Full sample
            float gn = 0.0, sspt = 0.0;
            statis(is, ntot, yy.data(), dd.data(),
                   fc::FD_USE_PDF_STATIS ? (nbin - 1) : 0, gn, sspt);

            // Count non-empty regions
            int g_prime = 0;
            for (int ijack = 0; ijack < njack; ++ijack)
                if (w_jk[ijack] > 0.0) g_prime++;

            // Jackknife variance
            float exterm = 0.0;
            if (g_prime > 0) {
                for (int ijack = 0; ijack < njack; ++ijack)
                    if (w_jk[ijack] > 0.0)
                        exterm += (1.0f - w_jk[ijack] / float(ntot)) * gg_jk[ijack];
            }
            float summ = 0.0;
            if (g_prime >= 2) {
                for (int ijack = 0; ijack < njack; ++ijack) {
                    if (w_jk[ijack] > 0.0) {
                        float h_j = float(ntot) / w_jk[ijack];
                        // Distinct, very large integer counts can round to
                        // identical floats. Form h-1 before narrowing then.
                        if (h_j == 1.0f) {
                            const double delta = double(ntot - excluded[ijack]) / excluded[ijack];
                            const double t = (1.0 - g_prime + delta) * gn
                                             - delta * gg_jk[ijack] + exterm;
                            summ += static_cast<float>(t * t / delta);
                            continue;
                        }
                        float t2 = ((h_j - float(g_prime)) * gn
                                    - (h_j - 1.0f) * gg_jk[ijack] + exterm);
                        t2 = t2 * t2 / (h_j - 1.0f);
                        summ += t2;
                    }
                }
                sspt = std::sqrt(summ / float(g_prime));
            } else {
                sspt = 0.0;
            }
            arr[i * 4 + 1] = gn;     // c_best
            arr[i * 4 + 2] = sspt;   // sigma (jackknife)
        }

        if (rank == 0) {
            arr[i * 4 + 3] = float(ntot);
            std::cout << i << "  " << arr[i * 4 + 0] << "  "
                      << arr[i * 4 + 1] << "  " << arr[i * 4 + 2] << "  "
                      << arr[i * 4 + 3] << std::endl;
        }
    }
}
