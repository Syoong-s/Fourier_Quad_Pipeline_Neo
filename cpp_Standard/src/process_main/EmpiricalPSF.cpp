#include "process_main/EmpiricalPSF.hpp"
#include "LensingConfig.hpp"

#include <Eigen/Dense>
#include <Eigen/Sparse>
#include <algorithm>
#include <cmath>
#include <utility>

namespace EmpiricalPSF {
namespace {

constexpr int radius = side / 2;
constexpr int nPixel = side * side;
using Images = Eigen::Matrix<double, Eigen::Dynamic, Eigen::Dynamic, Eigen::RowMajor>;
using Sparse = Eigen::SparseMatrix<double>;

struct Star {
    Eigen::RowVectorXd pixels;
    Sparse sampleX, sampleY;
    std::array<double, terms> basis;
    double weight;
};

// Function: Obtain a median from a finite, nonempty set of sky samples.
// Method: Partition in place; average the middle pair for an even count.
double median(std::vector<double>& data) {
    const auto middle = data.begin() + data.size() / 2;
    std::nth_element(data.begin(), middle, data.end());
    if (data.size() % 2) return *middle;
    return 0.5 * (*middle + *std::max_element(data.begin(), middle));
}

// Function: Evaluate Keys' cardinal cubic at one native-pixel separation.
// Method: Four-node cubic convolution (a=-1/2), zero outside two pixels.
double cardinal(double t) {
    t = std::abs(t);
    if (t < 1) return 1.0 + t * t * (1.5 * t - 2.5);
    if (t < 2) return -0.5 * (t - 1.0) * (t - 2.0) * (t - 2.0);
    return 0.0;
}

// Function: Map empirical grid values to observed native pixels on one axis.
// Method: For centroid phase f, detector pixel k observes the ePSF at k-f.
Sparse sampling(double phase) {
    Sparse result(side, side);
    std::vector<Eigen::Triplet<double>> entries;
    for (int i = 0; i < side; ++i) {
        const double point = i - phase;
        const int first = static_cast<int>(std::floor(point)) - 1;
        for (int j = std::max(0, first); j <= std::min(side - 1, first + 3); ++j) {
            const double value = cardinal(point - j);
            if (value != 0) entries.emplace_back(i, j, value);
        }
    }
    result.setFromTriplets(entries.begin(), entries.end());
    return result;
}

// Function: Prepare one selected star without a parametric profile or image shift.
// Method: Estimate residual sky outside r=27, centroid by signed first moments
// in an 8-pixel-radius core, and flux in a 22-pixel-radius aperture. The data
// supplied to the fit consist of untouched native samples after sky/flux scaling.
bool prepare(const float* stamp, int n, int nx, int ny,
             const Candidate& selected, Star& star) {
    if (!(selected.x >= 1 && selected.x <= nx && selected.y >= 1 && selected.y <= ny))
        return false;
    const int middle = n / 2;
    std::vector<double> outer;
    for (int y = 0; y < n; ++y) {
        for (int x = 0; x < n; ++x) {
            const double value = stamp[y * n + x];
            if (!std::isfinite(value)) return false;
            const int dx = x - middle, dy = y - middle;
            if (dx * dx + dy * dy >= radius * radius) outer.push_back(value);
        }
    }
    const double sky = median(outer);
    for (double& v : outer) v = std::abs(v - sky);
    const double noise = 1.4826022185 * median(outer);
    double light = 0.0, mx = 0.0, my = 0.0;
    for (int dy = -8; dy <= 8; ++dy) {
        for (int dx = -8; dx <= 8; ++dx) {
            if (dx * dx + dy * dy > 64) continue;
            const double value = stamp[(middle + dy) * n + middle + dx] - sky;
            mx += dx * value;
            my += dy * value;
            light += value;
        }
    }
    if (!(light > 0)) return false;
    const double cx = middle + mx / light, cy = middle + my / light;
    if (!std::isfinite(cx) || !std::isfinite(cy) ||
        std::abs(cx-middle) > 3 || std::abs(cy-middle) > 3) return false;
    const int ix = static_cast<int>(std::lround(cx)), iy = static_cast<int>(std::lround(cy));
    if (ix-radius < 0 || iy-radius < 0 || ix+radius >= n || iy+radius >= n) return false;
    double aperture = 0.0;
    star.pixels.resize(nPixel);
    for (int y = -radius; y <= radius; ++y) {
        for (int x = -radius; x <= radius; ++x) {
            const double value = stamp[(iy+y)*n + ix+x] - sky;
            star.pixels[(y+radius)*side+x+radius] = value;
            const double u = ix+x-cx, v = iy+y-cy;
            if (u*u + v*v <= 22*22) aperture += value;
        }
    }
    if (!(aperture > 0 && std::isfinite(aperture))) return false;
    star.pixels /= aperture;
    // Capping the inverse normalized noise limits the leverage of a single
    // unusually bright star. A noise-free synthetic stamp attains this cap.
    star.weight = noise > 0 ? std::min(1.0, aperture / (10000.0 * noise)) : 1.0;
    star.sampleX = sampling(cx-ix);
    star.sampleY = sampling(cy-iy);
    const double x = 2*selected.x/nx-1, y = 2*selected.y/ny-1;
    star.basis = {1,x,y,x*x,x*y,y*y,x*x*x,x*x*y,x*y*y,y*y*y};
    return true;
}

// Function: Apply the native observation operator or its Euclidean adjoint.
// Method: Use the same zero-padded cardinal cubic grid on each axis, so actual
// observed stars need no pre-shifting or grouping by pixel phase.
Images sample(const Star& star, const Eigen::Map<const Images>& plane, bool adjoint) {
    if (adjoint) {
        const Images tmp = star.sampleY.transpose() * plane;
        return tmp * star.sampleX;
    }
    const Images tmp = star.sampleY * plane;
    return tmp * star.sampleX.transpose();
}

// Function: Apply the normal matrix in orthonormal spatial coordinates.
// Method: Project coefficient planes to each star, forward sample, then apply
// the exact transpose; a small ridge controls weakly observed Nyquist modes.
Images normal(const Images& input, const Eigen::MatrixXd& q,
              const Eigen::MatrixXd& regularization, const std::vector<Star>& stars) {
    Images projected = q * input;
    for (int s = 0; s < projected.rows(); ++s) {
        const Eigen::Map<const Images> plane(projected.row(s).data(), side, side);
        const Images observed = sample(stars[s], plane, false);
        const Eigen::Map<const Images> frame(observed.data(), side, side);
        const Images back = sample(stars[s], frame, true);
        projected.row(s) = Eigen::Map<const Eigen::RowVectorXd>(back.data(), nPixel);
    }
    return q.transpose() * projected + regularization * input;
}

// Function: Suppress native-pixel sky fluctuations in poorly illuminated PSF wings.
// Method: Redistribute each outer grid pixel's signed flux over a compact
// separable tent, conserving each coefficient plane's sum (also at the edge).
// All ten planes use the same linear operation. The inner 6-pixel core is
// untouched and anisotropic features wider than the local window are retained.
Eigen::MatrixXd smoothWings(const Eigen::MatrixXd& coefficients) {
    Eigen::MatrixXd result = Eigen::MatrixXd::Zero(terms, nPixel);
    for (int y = 0; y < side; ++y) {
        for (int x = 0; x < side; ++x) {
            const double distance = std::hypot(x - radius, y - radius);
            const double span = 1.0 + std::clamp((distance - 6.0) / 3.0, 0.0, 7.0);
            const int reach = static_cast<int>(std::ceil(span)) - 1;
            const int x0 = std::max(0, x - reach), x1 = std::min(side - 1, x + reach);
            const int y0 = std::max(0, y - reach), y1 = std::min(side - 1, y + reach);
            double sumX = 0.0, sumY = 0.0;
            for (int i = x0; i <= x1; ++i) sumX += 1.0 - std::abs(i - x) / span;
            for (int j = y0; j <= y1; ++j) sumY += 1.0 - std::abs(j - y) / span;
            const auto pixel = coefficients.col(y * side + x) / (sumX * sumY);
            for (int j = y0; j <= y1; ++j) {
                const double v = 1.0 - std::abs(j - y) / span;
                for (int i = x0; i <= x1; ++i) {
                    const double u = 1.0 - std::abs(i - x) / span;
                    result.col(j * side + i) += (u * v) * pixel;
                }
            }
        }
    }
    return result;
}

}  // namespace

// Function: Jointly infer a spatially cubic pixelized effective PSF for a CCD.
// Method: Fit the normalized star samples with their own subpixel observation
// operator. QR separates spatial conditioning from the native interpolation;
// matrix-free conjugate gradients solve all ten coefficient planes together.
Fit fit(const std::vector<float>& pixels, int nx, int ny,
        const std::vector<Candidate>& selected) {
    Fit result;
    result.status = "insufficient_stars";
    constexpr int stampSide = LensingConfig::ns;
    constexpr std::size_t stride = stampSide * stampSide;
    std::vector<Star> stars;
    for (const Candidate& candidate : selected) {
        if (candidate.plane < 0 || static_cast<std::size_t>(candidate.plane) >= pixels.size()/stride) {
            result.status = "bad_candidate_index";
            return result;
        }
        Star star;
        if (prepare(pixels.data()+candidate.plane*stride, stampSide, nx, ny, candidate, star)) {
            stars.push_back(std::move(star));
            result.support.push_back({candidate.x, candidate.y});
        }
    }
    const int nstar = static_cast<int>(stars.size());
    if (nstar < LensingConfig::nstar_min_local) return result;
    Eigen::MatrixXd design(nstar, terms);
    Images data(nstar, nPixel);
    for (int s = 0; s < nstar; ++s) {
        const Star& star = stars[s];
        for (int t = 0; t < terms; ++t) design(s,t) = star.weight*star.basis[t];
        const Eigen::Map<const Images> observed(star.pixels.data(), side, side);
        const Images back = sample(star, observed, true);
        data.row(s) = star.weight * Eigen::Map<const Eigen::RowVectorXd>(back.data(), nPixel);
    }
    Eigen::ColPivHouseholderQR<Eigen::MatrixXd> qr(design);
    qr.setThreshold(1.e-5);
    if (qr.rank() != terms) {
        result.status = "rank_deficient";
        return result;
    }
    // Penalize weakly supported spatial derivatives, particularly cubic
    // extrapolation near chip edges. The data-only rank gate above remains
    // mandatory: regularization must never fabricate a measurable cubic.
    const double scale = std::sqrt(0.001 * design.col(0).squaredNorm());
    const std::array<int,terms> degree = {0,1,1,2,2,2,3,3,3,3};
    Eigen::MatrixXd augmented = Eigen::MatrixXd::Zero(nstar+terms,terms);
    augmented.topRows(nstar) = design;
    for (int t = 0; t < terms; ++t) augmented(nstar+t,t) = degree[t]*scale;
    Eigen::ColPivHouseholderQR<Eigen::MatrixXd> augmentedQR(augmented);
    const Eigen::MatrixXd orthogonal = augmentedQR.householderQ() *
                                       Eigen::MatrixXd::Identity(nstar+terms,terms);
    const Eigen::MatrixXd q = orthogonal.topRows(nstar);
    const Eigen::MatrixXd prior = orthogonal.bottomRows(terms);
    const Eigen::MatrixXd regularization = prior.transpose()*prior +
                                           0.02*Eigen::MatrixXd::Identity(terms,terms);
    Images residual = q.transpose()*data;
    Images direction = residual, model = Images::Zero(terms,nPixel);
    const double initial = residual.squaredNorm();
    double r2 = initial;
    for (int iteration = 0; iteration < 80 && r2 > initial*1.e-12; ++iteration) {
        const Images action = normal(direction,q,regularization,stars);
        const double denominator = (direction.array()*action.array()).sum();
        if (!(denominator > 0)) break;
        const double step = r2/denominator;
        model += step*direction;
        residual -= step*action;
        const double next = residual.squaredNorm();
        direction = residual + (next/r2)*direction;
        r2 = next;
    }
    if (!(initial > 0 && std::isfinite(r2) && r2 <= initial*1.e-12)) {
        result.status = "no_convergence";
        return result;
    }
    const Eigen::MatrixXd coeff = smoothWings(augmentedQR.solve(orthogonal*model));
    if (!coeff.allFinite() || !(coeff.row(0).sum() > 0)) {
        result.status = "invalid_model";
        return result;
    }
    result.coefficients.resize(static_cast<std::size_t>(nPixel)*terms);
    for (int pixel = 0; pixel < nPixel; ++pixel) {
        for (int t = 0; t < terms; ++t) result.coefficients[pixel*terms+t] = coeff(t,pixel);
    }
    result.status = "ok";
    return result;
}

}  // namespace EmpiricalPSF
