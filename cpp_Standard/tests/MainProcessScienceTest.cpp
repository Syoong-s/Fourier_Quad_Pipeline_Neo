#include "RuntimeConfig.hpp"
#include "general/NumericalRecipes.hpp"
#include "process_main/Astrometry.hpp"
#include "process_main/ExternalCatalogReader.hpp"
#include "process_main/PreProcess.hpp"
#include "process_main/PSFModel.hpp"
#include "process_main/PSFMorphology.hpp"
#include "process_main/SourceExtractor.hpp"
#include "process_main/UniversalUtils.hpp"

#include <fitsio.h>
#include <algorithm>
#include <cmath>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <limits>
#include <random>
#include <sstream>
#include <stdexcept>
#include <utility>
#include <vector>

namespace {

// ==========================================
// Function: Fail a test even in optimized builds
// Method: Pass the invariant's description to the test runner.
// ==========================================
void require(bool ok, const char* message) {
    if (!ok) throw std::runtime_error(message);
}

// ==========================================
// Function: Exercise amplifier geometry, including an odd-width chip
// Method: Place distinct sky profiles and 2*sigma^2 planes on the two sides.
// ==========================================
void checkGeometry() {
    SkyProfiles profiles{2, {1., 5., 10., 20., 3., 7., 30., 40.}};
    std::vector<float> image(9 * 4);
    require(profiles.subtract(9, 4, 2, image), "split sky dimensions");
    require(image[0] == -11 && image[3] == -15 && image[4] == -33 &&
            image[6] == -35 && image.back() == -47, "sky ordering or clamped interpolation");
    profiles.values.pop_back();
    require(!profiles.subtract(9, 4, 2, image), "truncated sky profile");
    require(SkyProfiles{}.subtract(9, 4, 1, image) && image.back() == -47, "old sky header");
    std::vector<float> sigma;
    require(SourceExtractor::buildSigmaMap(9, 4, 2, {8,0,0, 8,2,2}, sigma), "split sigma");
    require(sigma[3] == 2 && std::abs(sigma[4] - std::sqrt(10.)) < 1.e-6 &&
            std::abs(sigma.back() - std::sqrt(17.)) < 1.e-6, "observed x,y must be one based");
    require(!SourceExtractor::buildSigmaMap(9,4,2,{8,0,0, 0,0,0},sigma), "zero variance");
    require(!SourceExtractor::buildSigmaMap(9,4,1,{1,0},sigma), "truncated noise plane");
}

// ==========================================
// Function: Check stripe detection after reflections and transposition
// Method: Inject two bad line segments over sky noise with holes and a
//         protected star. Compare every classification on both grid parities.
// ==========================================
void checkStripes(int nx, int ny) {
    std::mt19937 rng(200419);
    std::normal_distribution<float> gaussian;
    std::vector<int> weight(nx * ny, 1);
    std::vector<float> image(nx * ny);
    for (int y = 0; y < ny; ++y) {
        for (int x = 0; x < nx; ++x) {
            const int i = y * nx + x;
            image[i] = gaussian(rng);
            if (x == 8 && y < 125) image[i] -= 1.5f;
            if (y == ny - 7 && x >= nx - 60) image[i] += 1.6f;
            if (x > 90 && x < 120 && y < 150) weight[i] = 0;
            if (std::abs(x - nx / 2) + std::abs(y - ny / 2) < 5) {
                image[i] += 1000.f;
                weight[i] = 2;
            }
        }
    }
    auto reference = weight;
    PreProcess::detectStripes(nx, ny, image, reference, 100, 200);
    require(!reference[8] && !reference[(ny - 7) * nx + nx - 1], "missed detector line defect");
    require(reference[(ny / 2) * nx + nx / 2] == 2, "bright footprint biased a stripe projection");
    for (int mode = 1; mode < 4; ++mode) {
        std::vector<int> other(nx * ny), position(nx * ny);
        std::vector<float> data(nx * ny);
        for (int y = 0; y < ny; ++y) {
            for (int x = 0; x < nx; ++x) {
                const int i = y * nx + x;
                const int j = mode == 1 ? (ny - 1 - y) * nx + x
                            : mode == 2 ? y * nx + nx - 1 - x : x * ny + y;
                other[j] = weight[i];
                data[j] = image[i];
                position[i] = j;
            }
        }
        if (mode == 3) PreProcess::detectStripes(ny, nx, data, other, 200, 100);
        else PreProcess::detectStripes(nx, ny, data, other, 100, 200);
        for (int i = 0; i < nx * ny; ++i)
            require(reference[i] == other[position[i]], "orientation-dependent bad line");
    }
}

// ==========================================
// Function: Distinguish diffuse light from narrow tracks and weak coherent lines
// Method: Set the projection width to one with a repeating zero-sum pattern.
//         Give a protected star a broad pedestal, add a bright one-pixel
//         track and arrange weak segments with and without a true neighbour.
// ==========================================
void checkStripeEvidence() {
    constexpr int nx = 1000, ny = 800;
    constexpr int phase[] = {-1, 0, 1, 0};
    std::vector<float> image(nx * ny);
    std::vector<int> weight(nx * ny, 1);
    for (int y = 0; y < ny; ++y) {
        for (int x = 0; x < nx; ++x) {
            const int i = y * nx + x;
            image[i] = 0.1f * phase[y % 4] + phase[x % 4] / std::sqrt(200.0f);
            if (x >= 200 && x < 300 && y >= 312 && y < 372) image[i] += 0.75f;
            if ((std::abs(x - 250) <= 2 && std::abs(y - 340) <= 2)
                || (x >= 500 && x < 580 && y == 510)) {
                image[i] += 8.0f;
                weight[i] = 2;
            }
            if (y == 601 && x >= 400 && x < 600) image[i] -= 0.375f;
            if (y == 605 && x >= 100 && x < 200) image[i] -= 0.375f;
            // Two protected footprints. One projection is supported only
            // by the adjacent wing, the other persists over the whole row.
            if ((y >= 480 && y < 485 && x >= 710 && x < 740) ||
                (y >= 440 && y < 445 && x >= 810 && x < 840)) {
                weight[i] = 2;
                image[i] += 10.0f;
            }
            if (y == 485 && x >= 710 && x < 740) image[i] += 1.6f;
            if (y == 445 && x >= 800 && x < 900) image[i] += 0.55f;
            if ((y == 701 && x >= 900) || (y == 702 && x < 100))
                image[i] = 0.375f + phase[x % 4] / std::sqrt(200.0f);
        }
    }
    PreProcess::detectStripes(nx, ny, image, weight, 100, 200);
    require(weight[340 * nx + 250] == 2 && weight[340 * nx + 253] == 1,
            "diffuse light triggered a stripe on a star");
    require(!weight[510 * nx + 535], "a thin bright track hid inside the protected source mask");
    require(!weight[601 * nx + 405] && !weight[601 * nx + 505],
            "two aligned weak segments failed to corroborate each other");
    require(weight[605 * nx + 126] == 1, "an isolated weak fluctuation vetoed a full segment");
    require(weight[485 * nx + 723] == 1 && weight[485 * nx + 799] == 1,
            "the source wing alone triggered an isolated row");
    require(!weight[445 * nx + 823] && !weight[445 * nx + 895],
            "a nearby source hid a sky-supported row defect");
    require(weight[701 * nx + 999] == 1 && weight[702 * nx] == 1,
            "opposite edges corroborated each other across a row boundary");
}

// ==========================================
// Function: Round-trip a floating norm map from a scaled integer template
// Method: Verify detector matching, BLANK masking, profile decoding, legacy files,
//         stale keywords and rejection of a partial new header.
// ==========================================
void checkMetadata(const std::string& dir) {
    const auto raw = dir + "/integer.fits", norm = dir + "/norm.fits", old = dir + "/old.fits";
    fitsfile* file = nullptr;
    int status = 0, id = 12, blank = -32768;
    long dims[2] = {9, 4};
    short pixels[36] = {};
    pixels[23] = static_cast<short>(blank);
    double zero = 32768., scale = 2.;
    fits_create_file(&file, raw.c_str(), &status);
    fits_create_img(file, SHORT_IMG, 2, dims, &status);
    fits_write_img(file, TSHORT, 1, 36, pixels, &status);
    fits_update_key(file, TINT, "CCDNUM", &id, nullptr, &status);
    fits_update_key(file, TINT, "BLANK", &blank, nullptr, &status);
    fits_update_key(file, TDOUBLE, "BZERO", &zero, nullptr, &status);
    fits_update_key(file, TDOUBLE, "BSCALE", &scale, nullptr, &status);
    fits_close_file(file, &status);
    require(!status, "create scaled image");
    int nx, ny;
    std::vector<float> data;
    require(!FitsIO::readCalibration(raw,nx,ny,data,11,true), "wrong detector was accepted");
    require(FitsIO::readCalibration(raw,nx,ny,data,12,true) && data[0] == zero &&
            !std::isfinite(data[23]), "scaled integer BLANK");
    const auto flat = dir + "/flat_12_weight.fits";
    std::filesystem::copy_file(raw, flat);
    int physical = 0;
    require(FitsIO::readImage(raw,nx,ny,data,&physical) && physical == 12, "detector readback");
    require(FitsIO::readFlatField(dir,11,physical,nx,ny,data), "wrong flat selected by file suffix");
    fits_open_file(&file, flat.c_str(), READWRITE, &status);
    fits_delete_key(file, "CCDNUM", &status);
    fits_close_file(file, &status);
    require(!status && FitsIO::readFlatField(dir,12,0,nx,ny,data), "headerless canonical flat");
    require(!FitsIO::readFlatField(dir,11,physical,nx,ny,data), "unverified flat remap");
    const std::vector<double> bg{1.,2.,3.,4.}, sig{8.,0.,0.,12.,0.5,0.};
    std::vector<float> expected(36, 0.1234567f);
    expected[0] = -1;
    expected[23] = -1000;
    SkyProfiles sky{2, {0.01,0.02,-0.03,0.04,0.05,-0.06,0.07,0.08}}, read;
    std::vector<double> b, s;
    require(FitsIO::writeNormHDU(raw,norm,9,4,expected,bg,sig,2,2,false,sky), "write norm");
    require(FitsIO::readNormHDU(norm,nx,ny,data,b,s,2,2,&read) && nx == 9 && ny == 4 &&
            data == expected && b == bg && s == sig && read.spacing == sky.spacing &&
            read.values == sky.values, "norm lost precision or profile metadata");
    const std::vector<double> new_bg{5.,6.,7.,8.};
    require(FitsIO::writeNormHDU(norm,old,9,4,expected,new_bg,sig,2,2,false), "rewrite norm");
    require(FitsIO::readNormHDU(old,nx,ny,data,b,s,2,2,&read) && b == new_bg &&
            !read.spacing && read.values.empty(), "stale sky coefficients on a legacy norm");
    fits_open_file(&file, norm.c_str(), READWRITE, &status);
    fits_delete_key(file, "FQSKYBIN", &status);
    fits_close_file(file, &status);
    require(!status && !FitsIO::readNormHDU(norm,nx,ny,data,b,s,2,2,&read),
            "an orphan residual profile must not be ignored");
}

// ==========================================
// Function: Test the background and noise fit against known sky truth
// Method: Add horizontal pixel correlations to Gaussian noise, a steep curved
//         background, bright objects and a fully masked block.
// ==========================================
void checkSkyFit() {
    constexpr int nx = 800, ny = 1000;
    std::mt19937 rng(24973);
    std::normal_distribution<double> normal;
    std::vector<float> values(nx*ny), noise(nx*ny);
    std::vector<int> weight(nx*ny,1);
    for (int y = 0; y < ny; ++y) {
        double prev = normal(rng);
        for (int x = 0; x < nx; ++x) {
            const int i = y*nx+x;
            const double u = 2.*x/(nx-1)-1, v = 2.*y/(ny-1)-1;
            const double current = normal(rng);
            noise[i] = 4.0*(current+0.17*prev)/std::hypot(1.,0.17);
            prev = current;
            values[i] = 150 + 45*v + 22*u*u - 9*u*v + 4*v*v*v + noise[i];
            if (x >= 200 && x < 400 && y >= 200 && y < 400) weight[i] = 0;
            if (x%117 < 3 && y%79 < 3) values[i] += 85;
        }
    }
    const auto original = weight;
    int error = 0;
    SkyProfiles sky;
    sky.spacing = 64;
    std::vector<double> bg;
    PreProcess::setBackground(0,nx,0,ny,nx,ny,values,weight,100,12,3,bg,error,&sky);
    require(!error && sky.subtract(nx,ny,1,values), "curved sky fit");
    double mse = 0;
    int count = 0;
    for (int y = 0; y < ny; ++y) for (int x = 0; x < nx; ++x) {
        const int i = y*nx+x;
        if (!weight[i] || (x%117 < 3 && y%79 < 3)) continue;
        const double delta = (values[i]-noise[i])/4.;
        mse += delta*delta;
        ++count;
    }
    require(std::sqrt(mse/count) < 0.025, "sky RMS exceeds 2.5 percent of one sigma");
    std::vector<float> mirrored(values.rbegin(), values.rend());
    std::vector<int> mirrorWeight(weight.rbegin(), weight.rend());
    double a, b, c, am, bm, cm;
    PreProcess::setSig(0,nx,0,ny,nx,ny,values,weight,a,b,c,error,LensingConfig::sig_scale);
    require(!error && weight == original, "the fit mask leaked into the source mask");
    PreProcess::setSig(0,nx,0,ny,nx,ny,mirrored,mirrorWeight,am,bm,cm,error,LensingConfig::sig_scale);
    require(!error, "reflected noise fit failed");
    for (int x : {1,nx}) for (int y : {1,ny}) {
        require(std::abs(std::sqrt((a+b*x+c*y)/2.)/4.-1.) < 0.025,
                "variance plane underestimated correlated noise");
        const double flipValue = am+bm*(nx+1-x)+cm*(ny+1-y);
        require(std::abs(flipValue-(a+b*x+c*y)) < 1.e-6, "noise fit prefers one corner");
    }
}

// ==========================================
// Function: Distinguish a supported marginal gradient from a pathological plane
// Method: Fit the same standardized Gaussian field on two variance ramps.
//         The bounded adjustment must preserve a real slope and reject
//         the extreme gradient without modifying the caller's image.
// ==========================================
void checkVarianceGuard() {
    constexpr int nx = 800, ny = 1000;
    std::mt19937 rng(372);
    std::normal_distribution<float> normal;
    std::vector<float> data(nx*ny);
    std::vector<int> weight(nx*ny,1);
    for (float& value : data) value = normal(rng);
    for (const double slope : {0.625,0.85}) {
        std::vector<float> image(data);
        for (int y = 0; y < ny; ++y) {
            const double sigma = 5.*std::sqrt(1.0+slope*(2.*y/(ny-1)-1.));
            for (int x = 0; x < nx; ++x) image[y*nx+x] *= sigma;
        }
        const auto original = image;
        double a, b, c;
        int error = 0;
        PreProcess::setSig(0,nx,0,ny,nx,ny,image,weight,a,b,c,error,LensingConfig::sig_scale);
        if (slope > 0.8) {
            require(error && image == original, "unsupported noise gradient silently accepted");
        } else {
            require(!error, "marginal gradient rejected");
            const double minimum = a + b * nx / 2 + c;
            const double maximum = minimum + c * (ny - 1);
            require(minimum > 0.0 && maximum/minimum <= LensingConfig::sig_max_plane_ratio &&
                    maximum/minimum > 3.6, "marginal gradient dropped or overcorrected");
        }
    }
}

// ==========================================
// Function: Verify gradient statistics and the position of a sharp defect
// Method: Reflect sampled edges with a sign reversal and an unused stride
//         column. Check a spike from both sides in a noisy sky image.
// ==========================================
void checkGradients() {
    constexpr int nx = 401, ny = 500, stride = nx+1;
    std::mt19937 rng(146);
    std::normal_distribution<float> normal;
    std::vector<float> a(ny*stride,1.e6f), b(ny*stride,1.e6f), sky(nx*ny);
    for (int y = 0; y < ny; ++y) for (int x = 0; x < nx; ++x) {
        const float value = normal(rng);
        a[y*stride+x] = value;
        b[y*stride+nx-1-x] = -value;
        sky[y*nx+x] = value;
    }
    float s1, m1, s2, m2;
    ImageProcessing::getSigMed(nx,ny,a,s1,m1,stride);
    ImageProcessing::getSigMed(nx,ny,b,s2,m2,stride);
    require(s1 > 0.9 && s1 < 1.1 && s1 == s2 && m1 == -m2, "signed gradient changed on reflection");
    const int spike = 183*nx+120;
    sky[spike] = 120;
    for (int pass = 0; pass < 2; ++pass) {
        const int i = pass ? nx*ny-1-spike : spike;
        std::vector<int> weight(nx*ny,1);
        auto norm = sky;
        for (auto& value : norm) value += 100.;
        int error = 0;
        PreProcess::locateDefects(nx,ny,norm,sky,weight,500,6,error,1);
        require(!error && !weight[i] && weight[i-1] && weight[i+1] && weight[i-nx] && weight[i+nx],
                "sharp edge rejected a healthy endpoint");
        std::reverse(sky.begin(),sky.end());
    }
}

// ==========================================
// Function: Check the association between a detection and its source stamp
// Method: Move a bright core progressively out of reach of a subpixel target.
// ==========================================
void checkAnchors() {
    using Anchor = ImageProcessing::SourceAnchor;
    constexpr int n = LensingConfig::nl, m = n/2;
    std::vector<float> stamp(n*n,0);
    for (int x = 3; x <= 7; ++x) stamp[m*n+m+x] = x==6 ? 7 : 2.5f;
    const auto select = [&](Anchor anchor, bool hole = false, int peakX = 6) {
        std::vector<int> weight(n*n,1);
        if (hole) weight[m*n+m] = 0;
        int bx[2], by[2], area, ha, flag = 0, px, py;
        double flux, peak, hf, radius;
        ImageProcessing::markSource(n,stamp,weight,1,2,4,bx,by,flux,area,peak,hf,ha,
                                    flag,radius,px,py,anchor);
        return flag > 0 && px == m+peakX && py == m;
    };
    require(select({}), "default nearest-core policy");
    require(!select({Anchor::BlindPeak}), "blind detection jumped to a different island");
    require(!select({Anchor::Projected,0.4,0,2}), "detached forced neighbour");
    stamp[m*n+m+2] = 2.5f;
    require(select({Anchor::Projected,0.4,0,2}), "extended footprint on target");
    require(!select({Anchor::Projected,-0.4,0,2}), "rounding changed the matching distance");
    require(!select({Anchor::Projected,0.4,0,2},true), "forced masked centre");
    stamp[m*n+m] = stamp[m*n+m+1] = 2.5f;
    require(select({Anchor::BlindPeak}), "connected blind peak lost after flattening");
    require(select({Anchor::Projected,0.49,-0.49,0.0}),
            "subpixel target inside the source pixel failed strict matching");
    require(select({Anchor::Projected,-0.5,0.3,0.1}),
            "fractional tolerance excluded the pixel containing the projection");
    require(!select({Anchor::Projected,0.49,-0.49,0.0},true),
            "masked centre passed strict subpixel matching");
    stamp[m*n+m] = 0.0f;
    require(!select({Anchor::Projected,0.49,-0.49,0.0}),
            "strict matching accepted a footprint on a neighbouring pixel");
    std::fill(stamp.begin(),stamp.end(),0.0f);
    stamp[m*n+m+3] = 5.0f;
    require(!select({Anchor::Projected,0,0,2},false,3), "detached peak without centred flux");
    for (int dy = -3; dy <= 3; ++dy) for (int dx = -3; dx <= 3; ++dx) {
        if (dx*dx+dy*dy < 9) stamp[(m+dy)*n+m+dx] = 1.6f;
    }
    require(select({Anchor::Projected,0,0,2},false,3), "lost central low-surface-brightness flux");
    require(!select({Anchor::Projected,-0.1,0,2},false,3), "supplement beyond peak limit");
    stamp[m*n+m+3] = 55.0f;
    require(!select({Anchor::Projected,0,0,2},false,3), "off-centre flux dominates aperture");
}

// ==========================================
// Function: Check shrinkage at projected detection boundaries
// Method: Straddle the core, growth, neighbor and aperture thresholds and
//         verify that the original noise scale still normalizes the flux.
// ==========================================
void checkProjectedSigma() {
    using SourceExtractor::projectedCheckSigma;
    using Anchor = ImageProcessing::SourceAnchor;
    for (double r : {.75, .99, 1., 1.01, 1.25}) {
        require(projectedCheckSigma(7.,r,0.) == 7.*r, "zero tau must preserve the exact width");
        require(projectedCheckSigma(7.,r,std::numeric_limits<double>::max()) == 7.,
                "large finite tau should approach the plane");
        const double d = r-1.;
        const double expected = 7.*(1. + d*d*d/(d*d + .0001));
        require(std::abs(projectedCheckSigma(7.,r,.01)-expected) < 1.e-13, "wrong shrinkage fraction");
    }
    const double high = projectedCheckSigma(1.,1.01,.01);
    const double low = projectedCheckSigma(1.,.99,.01);
    require(std::abs(high-1.005) < 1.e-14 && std::abs(low-.995) < 1.e-14,
            "a one-percent deviation should be halved at tau=0.01");
    constexpr int n = LensingConfig::nl, m = n/2, c = m*n+m;
    std::vector<float> stamp(n*n,0);
    int area, ha;
    double flux, peak, hf;
    // ==========================================
    // Function: Evaluate one stamp with independent measurement and check widths
    // Method: Rebuild the mask for each call to the production kernel.
    // ==========================================
    const auto select = [&](double sig, double check, Anchor::Mode mode = Anchor::Projected) {
        std::vector<int> weight(n*n,1);
        int bx[2], by[2], px, py, flag = 0;
        double radius;
        ImageProcessing::markSource(n,stamp,weight,sig,2.,4.,bx,by,flux,area,peak,hf,ha,
                                    flag,radius,px,py,{mode,0.,0.,2.,check});
        return flag > 0;
    };
    stamp[c] = 4.03f;
    stamp[c+1] = 2.018f;
    require(!select(1.01,0.) && select(1.01,high) && area == 2 && ha == 2,
            "projected core and growth must use the same check width");
    require(std::abs(peak*1.01-stamp[c]) < 1.e-12 && std::abs(flux*1.01-stamp[c]-stamp[c+1]) < 1.e-12
            && hf == flux, "shrinkage changed the photometric normalization");
    require(!select(1.01,high,Anchor::BlindPeak) && !select(1.01,high,Anchor::NearestCore),
            "check width leaked into a nonprojected branch");
    stamp[c] = 3.97f;
    require(select(.99,0.) && !select(.99,low), "negative local correction was not shrunk");

    stamp[c] = 5.f;
    stamp[c+1] = 0.f;
    stamp[c+2] = 4.03f;
    require(select(1.01,0.) && !select(1.01,high), "neighbor mask used the wrong core threshold");
    stamp[c+2] = 0.f;
    stamp[c+3] = 5.f;
    // Choose a central pedestal that gives aperture S/N 5 at sigma = 1.0075.
    for (int y = -2; y <= 2; ++y) for (int x = -2; x <= 2; ++x)
        stamp[c+y*n+x] = 1.023595f;
    require(!select(1.01,0.) && select(1.01,high), "aperture support used the wrong width");
}

// ==========================================
// Function: Check the influence of faint Type 4 stars on the local model
// Method: Verify effective support and compare weighted QR, the constant
//         coefficient and analytic leverage to explicit weighted sums.
// ==========================================
void checkFitWeights() {
    using namespace PSFModel::Internal;
    const int minimum = LensingConfig::nstar_min_local;
    std::vector<double> snr(minimum, LensingConfig::SNR_PSF);
    require(type4FitWeights(snr).empty(), "sparse field had unequal weights");
    if (LensingConfig::psf_type4_snr_scale == 0.) return;
    for (int n : {minimum + 1, 3 * minimum}) {
        snr.resize(n);
        for (int i = 0; i < n; ++i) snr[i] = LensingConfig::SNR_PSF * (i % 2 ? 100. : 1.);
        auto w = type4FitWeights(snr);
        require(w.size() == snr.size() && w[0] > 0. && w[1] > w[0] &&
                w[1] <= 5. * w[0], "invalid Type 4 reliability range");
        std::vector<float> data;
        std::vector<std::array<double, 2>> xy;
        double sum = 0., square = 0., model = 0.;
        for (int i = 0; i < n; ++i) {
            xy.push_back({double(i), double(i % 3)});
            data.push_back(float(1 + i % 2));
            sum += w[i];
            square += w[i] * w[i];
            model += w[i] * data[i];
        }
        require(sum * sum / square >= minimum - 1.e-9, "too few effective stars");
        std::vector<double> coe, leverage;
        for (bool normalized : {true, false}) {
            require(fitPSFCoefficients(n,data,xy,1,1,100,100,normalized,coe,nullptr,&leverage,w)
                    == LinearSolve::SolveStatus::Normal, "weighted QR");
            require(coe.size() == 2 && std::abs(coe[0] - model/sum) < 1.e-10 &&
                    std::abs(coe[1] - model/sum) < 1.e-10, "incorrect weighted PSF mean");
            for (int i = 0; i < n; ++i) {
                const double deleted = (model - w[i]*data[i])/(sum-w[i]);
                require(std::abs(leverage[i] - w[i]/sum) < 1.e-10 &&
                        std::abs((data[i]-coe[0])/(1.-leverage[i]) - (data[i]-deleted)) < 1.e-10,
                        "analytic deletion disagrees with direct refit");
            }
        }
        w.front() = -1.;
        require(fitPSFCoefficients(n,data,xy,1,1,100,100,true,coe,nullptr,nullptr,w)
                == LinearSolve::SolveStatus::FailedSolver, "negative weight accepted");
    }
    snr[1] = std::numeric_limits<double>::quiet_NaN();
    require(type4FitWeights(snr).empty(), "invalid SNR must use equal weights");
}

// ==========================================
// Function: Check random blank selection and amplitude transfer
// Method: Expose just one eligible third-ring cutout. Its checkerboard has
//         a known RMS different from the model. Keep a second one across the seam.
// ==========================================
void checkBlanks() {
    constexpr int nx = 1200, ny = 800, cx = 450, cy = 400;
    constexpr int side = LensingConfig::nl;
    std::vector<int> weight(nx*ny,0);
    std::vector<float> array(nx*ny), stamp(LensingConfig::nsns);
    SourceExtractor::StampNoise sigma;
    sigma.plane.assign(nx * ny, 1.1f);
    // ==========================================
    // Function: Expose one expanded cutout
    // Method: Alternate signs while keeping the exterior masked.
    // ==========================================
    const auto enable = [&](int xc) {
        for (int y = cy-side/2; y < cy+side/2; ++y)
            for (int x = xc-side/2; x < xc+side/2; ++x) {
                weight[y*nx+x] = 1;
                array[y*nx+x] = (x+y)%2 ? -0.825f : 0.825f;
            }
    };
    // ==========================================
    // Function: Repeat the actual Type 2 selection with the modified mask
    // Method: Rebuild sky support and return the selected fill amplitude.
    // ==========================================
    const auto find = [&]() {
        sigma.local.build(nx, ny, 2, array, weight);
        return SourceExtractor::findNoise(stamp, nx, ny, array, weight, sigma, cx+1, cy+1, 1.);
    };
    enable(cx+3*side);
    require(find() == 0., "blank crossed the amplifier boundary");
    enable(cx-3*side);
    require(find() == 1., "third-ring blank unavailable");
    require(std::all_of(stamp.begin(),stamp.end(),[](float f) {
        return std::abs(std::abs(f)-0.75f) < 1.e-5f;
    }), "the model ratio, not a realization's measured variance, must scale the blank");
    weight[cy*nx+cx-3*side] = 2;
    require(find() == 0., "blank accepted a catalogued source");
}

// ==========================================
// Function: Exercise local matching using a single eligible physical blank
// Method: Give the plane equal values at both positions and put different
//         scatter in disjoint sky shells. A change to either central cutout
//         must have no effect on the predicted scale.
// ==========================================
void checkLocalBlanks() {
    constexpr int nx = 1537, ny = 1152, cx = 352, cy = 576;
    constexpr int side = LensingConfig::nl, bx = cx + 2 * side;
    std::vector<int> weight(nx * ny, 1);
    std::vector<float> array(nx * ny), stamp(LensingConfig::nsns);
    SourceExtractor::StampNoise sigma;
    sigma.plane.assign(nx * ny, 1.f);
    // ==========================================
    // Function: Fill the independent near and broad sky shells
    // Method: Use signed pairs with unit unbiased tile variance at level one.
    // ==========================================
    const auto patch = [&](int x, int half, double level) {
        for (int v = cy - half; v < cy + half; ++v)
            for (int u = x - half; u < x + half; ++u)
                array[v * nx + u] = static_cast<float>(
                    level * std::sqrt(255. / 256.) * ((u + v) % 2 ? 1 : -1));
    };
    for (int y = 0; y < ny; ++y)
        for (int x = 0; x < nx; ++x)
            array[y * nx + x] = ((y + x) % 2 ? 1.f : -1.f) * std::sqrt(255.f / 256.f);
    for (int dx = -3; dx <= 3; ++dx) {
        for (int dy = -3; dy <= 3; ++dy) {
            if (std::max(std::abs(dx), std::abs(dy)) < 2 || (dx == 2 && !dy)) continue;
            weight[(cy + dy * side) * nx + cx + dx * side] = 2;
        }
    }
    patch(cx, 64, 1.15);
    patch(cx, 40, 1.);
    patch(bx, 40, .80);
    sigma.local.build(nx, ny, 2, array, weight, true);
    const double target = sigma.local.adjust(cx, cy, cy, 1.);
    const double blank = sigma.local.adjust(bx, cy, cy, 1.);
    require(target > 1.13 && target < 1.16 && std::abs(blank - 1.) < 1.e-5,
            "local target excursion lost or blank core used");
    const double used = SourceExtractor::findNoise(stamp, nx, ny, array, weight, sigma, cx+1, cy+1, 1.);
    require(std::abs(used - target) < 1.e-10, "different fill amplitude for source and blank");
    require(std::abs(stamp[0] - array[(cy-32)*nx+bx-32] * target / blank) < 2.e-6,
            "wrong local transfer factor");
    if constexpr (LensingConfig::NstampType == 2) {
        const double effective = sigma.local.detectionFactor(cx, cy);
        require(effective > 1.13, "missing detection excursion");
        auto image = array;
        for (int y = cy - 1; y <= cy + 1; ++y)
            for (int x = cx - 1; x <= cx + 1; ++x)
                image[y * nx + x] = 3.f;
        image[cy * nx + cx] = 5.5f;
        std::vector<float> source(LensingConfig::nsns), noise(LensingConfig::nsns);
        int flag = 0, mx = 0, my = 0, area = 0;
        double peak = 0., flux = 0.;
        SourceExtractor::extractSourceAndNoise(
            flag, source, noise, nx, ny, image, weight, sigma, cx + 1.2, cy + 1., effective,
            mx, my, peak, flux, area, {ImageProcessing::SourceAnchor::Projected, .2, 0., 2.});
        require(flag >= 0 && std::abs(peak * effective - 5.5) < 1.e-5,
                "projected recheck ignored detection width");
        require(stamp == noise, "detection factor applied twice to blank amplitude");
        const double check = SourceExtractor::projectedCheckSigma(1.,effective,.15);
        image[cy * nx + cx] = static_cast<float>(2. * (effective + check));
        SourceExtractor::extractSourceAndNoise(
            flag, source, noise, nx, ny, image, weight, sigma, cx + 1.2, cy + 1., effective,
            mx, my, peak, flux, area, {ImageProcessing::SourceAnchor::Projected, .2, 0., 2., check});
        require(flag >= 0 && std::abs(peak * effective - image[cy * nx + cx]) < 1.e-5 && stamp == noise,
                "projected threshold changed the blank, flux normalization or stamp acceptance");
    }
    patch(cx, 40, 70.);
    patch(bx, 40, .95);
    sigma.local.build(nx, ny, 2, array, weight);
    require(std::abs(sigma.local.adjust(cx, cy, cy, 1.) - target) < 1.e-8 &&
            std::abs(sigma.local.adjust(bx, cy, cy, 1.) - blank) < 1.e-8,
            "a cutout entered its own prediction");
    patch(bx, 64, .81);
    patch(bx, 40, .80);
    sigma.local.build(nx, ny, 2, array, weight);
    require(SourceExtractor::findNoise(stamp, nx, ny, array, weight, sigma, cx+1, cy+1, 1.) == 0.,
            "plane-compatible but locally incompatible blank accepted");
    patch(bx, 64, 1.);
    patch(bx, 40, .80);
    for (int y = cy - 96; y < cy + 96; ++y)
        for (int x = cx - 96; x < cx + 96; ++x)
            weight[y * nx + x] = (x % 2) ? 2 : 0;
    sigma.local.build(nx, ny, 2, array, weight);
    require(sigma.local.adjust(cx, cy, cy, 2.) == 2., "missing sky did not use the noise plane");
}

// ==========================================
// Function: Check that independent sky predicts a weak spatial modulation
// Method: Vary the normalized width smoothly along one amplifier. Withhold
//         the source and a distant candidate region, then corrupt both and
//         alter the other amplifier. Verify isolation even near the seam.
// ==========================================
void checkLocalNoiseCalibration() {
    constexpr int nx = 1537, ny = 1536, cx = 544, cy = 768;
    constexpr int by = cy + 3 * LensingConfig::nl;
    std::vector<float> image(nx * ny);
    std::vector<int> weight(nx * ny, 1);
    for (int y = 0; y < ny; ++y) {
        const double scale = 1. + .025 * std::cos((y - cy) * std::acos(-1.) / 240.);
        for (int x = 0; x < nx; ++x)
            image[y * nx + x] = static_cast<float>(scale * ((x+y)%2 ? 1. : -1.));
    }
    SourceExtractor::LocalBlankNoise sky;
    sky.build(nx, ny, 2, image, weight, true);
    const double high = sky.adjust(cx, cy, cy, 1.);
    const double low = sky.adjust(cx, by, cy, 1.);
    const double edge = sky.adjust(nx / 2 - 1, cy, cy, 1.);
    require(high > 1.012 && low < .988, "weak coherent sky variation not recovered");
    const auto peak = sky.detectionFactor(cx + 1, cy + 1);
    const auto seam = sky.detectionFactor(nx / 2 - 1, cy);
    require(peak > 1.012 && sky.detectionFactor(cx, by) < .988,
            "held-out detection calibration lost weak coherent variation");
    auto corrupted = image;
    for (int y = cy + 1 - LensingConfig::ns_2; y < cy + 1 + LensingConfig::ns_2; ++y)
        for (int x = cx + 1 - LensingConfig::ns_2; x < cx + 1 + LensingConfig::ns_2; ++x)
            corrupted[y * nx + x] *= 1.6f;
    sky.build(nx, ny, 2, corrupted, weight, true);
    require(sky.detectionFactor(cx + 1, cy + 1) == peak,
            "interpolation used the central source stamp");
    for (int y = 0; y < ny; ++y) {
        for (int x = 0; x < nx; ++x) {
            if (x >= nx / 2 || (std::abs(x-cx) < 40 &&
                (std::abs(y-cy) < 40 || std::abs(y-by) < 40))) image[y * nx + x] *= 1.6f;
        }
    }
    sky.build(nx, ny, 2, image, weight, true);
    require(sky.detectionFactor(nx / 2 - 1, cy) == seam,
            "interpolation crossed the amplifier seam");
    require(std::abs(sky.adjust(cx, cy, cy, 1.) - high) < 1.e-9 &&
            std::abs(sky.adjust(cx, by, cy, 1.) - low) < 1.e-9,
            "source or third-ring pixels leaked into the calibration");
    require(std::abs(sky.adjust(nx / 2 - 1, cy, cy, 1.) - edge) < 1.e-9,
            "sky width crossed the amplifier seam");
    require(sky.adjust(nx - 1, ny - 1, ny - 1, 2.) > 0., "invalid partial edge cell");

    sky.build(nx, ny, 1, image, weight);
    require(sky.adjust(nx / 2, cy, cy, 1.) > high,
            "single-amplifier grid retained a stale split");
    sky.build(nx, ny - 1, 1, image, weight);
    require(sky.adjust(cx, cy, cy, 2.) == 2., "invalid geometry retained a stale correction");
    sky.build(1, 1, 1, {1.f}, {1}, true);
    require(sky.detectionFactor(0, 0) == 1.f, "incomplete tile did not fall back");
}

// ==========================================
// Function: Check both scan directions at and beyond 64-pixel boundaries
// Method: Require the original column-first order, diagonal growth and a
//         complete mask on a non-square image with two partial final words.
// ==========================================
void checkIslandOrder(const std::filesystem::path& root) {
    constexpr int nx = 135, ny = 131;
    const std::vector<std::pair<int,int>> centers{{5,128}, {63,63}, {63,99}, {124,8}, {133,129}};
    const auto dir = root / "islands";
    std::filesystem::create_directories(dir / "stamps/cat_Orig/test");
    std::vector<float> image(nx * ny);
    std::vector<int> expected(image.size(), 1);
    for (const auto& [x,y] : centers) {
        for (int j = -1; j <= 1; ++j) {
            for (int i = -1; i <= 1; ++i) {
                const int k = (y+j)*nx + x+i;
                image[k] = (i || j) ? 5.f : 10.f;
                expected[k] = 2;
            }
        }
    }
    // This group touches the second object only across a diagonal.
    for (int d = 2; d <= 5; ++d) {
        image[(63+d)*nx + 63+d] = 5.f;
        expected[(63+d)*nx + 63+d] = 2;
    }
    image[0] = 30.f;
    expected[0] = 0;
    image[2] = std::numeric_limits<float>::infinity();
    for (int mode : {1, 2}) {
        std::vector<int> mask(image.size(), 1);
        mask[0] = 0;
        SourceExtractor::StampNoise sigma;
        sigma.plane.assign(image.size(), 1.f);
        int error = 0;
        SourceExtractor::getExpoCatalog(dir.string(), "test_1", nx, ny, 1, mode,
                                        sigma, mask, image, error);
        require(error == 0 && mask == expected, "island membership or edge mask changed");
        std::ifstream raw(dir / "stamps/cat_Orig/test/test_1.cat");
        std::string header;
        std::getline(raw, header);
        double x, y, area, half, sig, total, flux, peak, radius;
        for (const auto& [cx,cy] : centers) {
            require((raw >> x >> y >> area >> half >> sig >> total >> flux >> peak >> radius)
                        && x == cx+1 && y == cy+1 && area == (cx == 63 && cy == 63 ? 13 : 9),
                    "island seed order or diagonal membership changed");
        }
        require(!(raw >> x), "duplicate detection in a partial word");
    }
}

// ==========================================
// Function: Check plane fits across repeated and changing sample geometries
// Method: Compare every coefficient and covariance with an uncached solve.
//         Include a different shape with the same number of points.
// ==========================================
void checkPlaneReuse() {
    UniversalUtils::PlaneFitCache cache;
    for (int k : {1, 2, 3, 4, 1}) {
        std::vector<Point3D> points;
        for (int i = 0; i < 35; ++i) {
            const int width = k >= 3 ? 7 : 5;
            points.push_back({double(i % width), double(i / width), std::sin(0.3 * k * i)});
        }
        std::array<double, 6> expectedCov{}, actualCov{};
        double a, b, c, x, y, z;
        require(UniversalUtils::findSlope2D(points, a, b, c, &expectedCov) &&
                UniversalUtils::findSlope2D(points, x, y, z, &actualCov, &cache) &&
                a == x && b == y && c == z && expectedCov == actualCov,
                "stale plane geometry, data or residual variance");
    }
}

// ==========================================
// Function: Trace one threshold crossing through both Stage 3 catalogues
// Method: Plant weak sources and marginal PSF candidates on opposite
//         amplifiers. Test both orders of significance and sky projection
//         using real catalogue writers and a known one-to-one WCS.
// ==========================================
void checkDetectionSigma(const std::filesystem::path& root) {
    namespace se = SourceExtractor;
    constexpr int nx = 1537, ny = 1536, left = 352, right = 1120;
    constexpr int weak = 512, bright = 1024;
    const double pix[2] = {768., 768.}, ref[2] = {51., -18.};
    const double cd[2][2] = {{-7.e-5, 0.}, {0., 7.e-5}}, pu[2][LensingConfig::npd] = {};
    std::vector<float> image(nx * ny);
    std::vector<int> valid(nx * ny, 1);
    for (int y = 0; y < ny; ++y) {
        for (int x = 0; x < nx; ++x) {
            const double sky = (x % 8 < 6) ? .65 : std::sqrt(4. * 255. / 256. - 3. * .65 * .65);
            image[y * nx + x] = (x < nx / 2 ? .90 : 1.10) * ((x+y)%2 ? sky : -sky);
        }
    }
    // Preserve each tile's variance while avoiding the checkerboard's
    // power-spectrum spikes in the covariance ring. Keep the 80-pixel
    // extraction boxes balanced so local plane subtraction is exact.
    std::mt19937 random(138501);
    for (int y = 0; y < ny; y += 16) {
        for (int x = 0; x + 16 <= nx; x += 16) {
            if (std::min(std::abs(x+8-left), std::abs(x+8-right)) < 48 &&
                std::min(std::abs(y+8-weak), std::abs(y+8-bright)) < 48) continue;
            for (int i = 255; i > 0; --i) {
                const int j = static_cast<int>(random() % (i + 1));
                std::swap(image[(y + i / 16) * nx + x + i % 16],
                          image[(y + j / 16) * nx + x + j % 16]);
            }
        }
    }
    const auto tile = (root / "sky.cat").string();
    std::ofstream catalog(tile);
    catalog << "ra dec zp\n" << std::setprecision(16);
    for (int cx : {left, right}) {
        for (int cy : {weak, bright}) {
            const float level = cy == weak ? (cx == left ? 1.9f : 2.1f)
                : (cx == left ? .94f : 1.04f) * LensingConfig::SNR_PSF / 3.;
            for (int y = cy - 1; y <= cy + 1; ++y)
                for (int x = cx - 1; x <= cx + 1; ++x) image[y * nx + x] = level;
            image[cy * nx + cx] = level * (cy == weak ? 2.f : 1.1f);
            double a, d, x = cx + 1.2, y = cy + .9;
            Astrometry::coordinateTransferPU(a, d, x, y, 1, pix, cd, ref, pu, LensingConfig::npd);
            catalog << a << " " << d << " 0.2\n";
        }
    }
    catalog.close();
    PipelineCatalog::CatalogLayout layout;
    layout.external_columns = 3;
    layout.external.dec = 1;
    layout.external.zp = 2;
    std::string error;
    require(ExternalCatalogReader::configure(layout, error), "test projection setup");
    valid[0] = 0;
    image[0] = 900.f;
    se::StampNoise sigma;
    sigma.plane.assign(image.size(), 1.f);
    for (int mode : {2, 1}) {
        const int expected = mode == 2 ? left : right;
        const auto out = root / ("mode-" + std::to_string(mode));
        for (const auto& name : {"cat_Orig", "dat_SrcInfo", "fits_Src", "fits_Noise",
                                 "dat_StarCanInfo", "fits_StarCan", "fits_StarCanN"})
            std::filesystem::create_directories(out / "stamps" / name / "test");
        auto mask = valid;
        auto norm = image;
        int code = 0;
        se::getExpoCatalog(out.string(), "test_1", nx, ny, 2, mode, sigma, mask, norm, code);
        const double r = sigma.local.detectionFactor(expected, weak);
        require(code == 0 && (mode == 2 ? (r > .89 && r < .93) : r == 1.),
                "unexpected detection width or stale calibration");
        require(mask[0] == 0 && mask[weak * nx + expected] == 2 &&
                mask[weak * nx + (mode == 2 ? right : left)] == 1,
                "pilot labels leaked into the final mask");
        require(norm == image, "detection normalization changed Stage 1 pixels");
        std::ifstream raw(out / "stamps/cat_Orig/test/test_1.cat");
        std::string header;
        std::getline(raw, header);
        double x, y, area, half, sig, total, flux, peak, radius;
        int count = 0, faint = 0;
        while (raw >> x >> y >> area >> half >> sig >> total >> flux >> peak >> radius) {
            ++count;
            if (y != weak + 1) continue;
            ++faint;
            require(x == expected + 1 && area == 9 && std::abs(sig - r) < 1.e-7 &&
                    std::abs(peak * r - image[weak*nx+expected]) < 1.e-6,
                    "wrong peak coordinate, width or significance");
        }
        require(count == 3 && faint == 1, "unexpected threshold crossings");
        for (bool projected : {false, true}) {
            int galaxies = 0, stars = 0;
            NumericalRecipes::seedRandom(811);
            if (projected) {
                se::genSourceExtCatalog(out.string(), {tile}, 1, "test_1", nx, ny, image, mask,
                    sigma, pix, cd, ref, pu, galaxies, code);
                se::genStarCandidateDirect(out.string(), "test_1", nx, ny, image, mask, sigma, stars, code);
            } else {
                se::genSourceCatalog(out.string(), "test_1", nx, ny, image, mask, sigma, galaxies, code);
                se::genStarCandidate(out.string(), "test_1", stars, code);
            }

            require(code == 0 && galaxies == 3 && stars == 1, "Stage 3 extraction or candidate gate");
            std::ifstream src(out / "stamps/dat_SrcInfo/test/test_1_source_info.dat");
            std::getline(src, header);
            faint = 0;
            double id, mx, my, flag;
            while (src >> id >> x >> y >> sig >> peak >> mx >> my >> flux >> area >> flag) {
                if (std::abs(y - (weak + 1)) > .5) continue;
                ++faint;
                require(std::abs(x - (expected + 1)) < .5 && std::abs(sig - r) < 1.e-5 &&
                        std::abs(peak*r - image[weak*nx+expected]) < 1.e-4,
                        "catalogue recheck ignored detection significance");
            }
            require(faint == 1, "weak source missing from final catalogue");
            std::ifstream star(out / "stamps/dat_StarCanInfo/test/test_1_star_can_info.dat");
            std::getline(star, header);
            require((star >> id >> x >> y >> flux) && x == expected + 1 && y == bright + 1 &&
                    flux >= LensingConfig::SNR_PSF, "wrong PSF candidate selected");
            if (!projected) {
                // Every test row corresponds to an existing plane. Only the
                // last has a finite SNR with a positive half-light area.
                star.close();
                src.close();
                std::ofstream(out / "stamps/dat_SrcInfo/test/test_1_source_info.dat")
                    << "header\n1 22 42 1 1 1 1 0 0 0\n2 22 42 1 1 1 1 100 0 0\n"
                    << "3 22 42 1 1 1 1 " << 2 * LensingConfig::SNR_PSF << " 1 0\n";
                se::genStarCandidate(out.string(), "test_1", stars, code);
                std::ifstream kept(out / "stamps/dat_StarCanInfo/test/test_1_star_can_info.dat");
                require(stars == 1 && std::getline(kept, header) && (kept >> id) && id == 3,
                        "zero-area candidate admitted to PSF selection");
            }
        }
        if (mode == 2) {
            // Hold the blind catalogue and the fitted sky fixed. Put each
            // projected peak halfway between its two possible core cuts.
            auto marginal = image;
            for (int cx : {left, right}) {
                const double local = sigma.local.detectionFactor(cx,weak);
                const double d = local - 1.;
                const double check = 1. + d*d*d/(d*d + .0001);
                for (int y = weak - 1; y <= weak + 1; ++y)
                    for (int u = cx - 1; u <= cx + 1; ++u) marginal[y*nx+u] = 2.5f;
                marginal[weak*nx+cx] = static_cast<float>(.5 * LensingConfig::core_thresh * (local + check));
            }
            int accepted = 0;
            NumericalRecipes::seedRandom(811);
            se::genSourceExtCatalog(out.string(), {tile}, 1, "test_1", nx, ny, marginal, mask,
                sigma, pix, cd, ref, pu, accepted, code);
            require(code == 0 && accepted == 3, "projected check should swap one weak source");
            const int selected = LensingConfig::NstampType == 1 ? left : right;
            const double local = sigma.local.detectionFactor(selected,weak);
            std::ifstream rows(out / "stamps/dat_SrcInfo/test/test_1_source_info.dat");
            std::getline(rows, header);
            double id, mx, my, flag;
            faint = 0;
            while (rows >> id >> x >> y >> sig >> peak >> mx >> my >> flux >> area >> flag) {
                if (std::abs(y - (weak + 1)) > .5) continue;
                ++faint;
                require(std::abs(x - (selected + 1)) < .5 && std::abs(sig - local) < 1.e-5
                        && std::abs(peak*local - marginal[weak*nx+selected]) < 1.e-4,
                        "projected threshold did not preserve the published local sigma and S/N");
            }
            require(faint == 1, "incorrect marginal projected membership");
        }
        if (mode == 2) {
            // A late row in a second tile removes the first bright island.
            // Repeat with a wide row that forces the bounded cache to replay.
            const auto position = [&](int cx, double zp) {
                double a, d, px = cx + 1.2, py = bright + .9;
                Astrometry::coordinateTransferPU(a, d, px, py, 1, pix, cd, ref, pu, LensingConfig::npd);
                std::ostringstream line;
                line << std::setprecision(16) << a << ' ' << d << ' ' << zp;
                return line.str();
            };
            const std::string other = (root / "second.cat").string();
            const std::string first = (root / "first.cat").string();
            const std::string retained = position(right, 0.2);
            std::ofstream(first) << "ra dec zp\nbroken\n151 1 0.2\n"
                                 << position(left, 0.2) << '\n' << retained << '\n';
            for (bool wide : {false, true}) {
                std::ofstream(other) << "second header\n" << position(left, 0.9)
                                     << (wide ? std::string(9 * 1024 * 1024, ' ') : "") << '\n';
                auto labels = mask;
                int accepted = 0;
                NumericalRecipes::seedRandom(811);
                se::genSourceExtCatalog(out.string(), {first, other}, 2, "test_1", nx, ny,
                                        image, labels, sigma, pix, cd, ref, pu, accepted, code);
                require(accepted == 1 && labels[bright * nx + left] == 0 &&
                        labels[bright * nx + right] == 2, "cross-tile deblending failed");
                std::ifstream rows(out / "stamps/dat_SrcInfo/test/test_1_source_info.dat");
                std::ifstream originals(out / "stamps/cat_Orig/test/test_1_orig.cat");
                std::string line;
                int id = 0;
                require(std::getline(rows, line) && (rows >> id) && id == 3 &&
                        std::getline(originals, line) && line == "ra dec zp" &&
                        std::getline(originals, line) && line == retained &&
                        !std::getline(originals, line), "projected ID, row or header changed");
            }
            int accepted = -1, rejected = 1;
            se::genSourceExtCatalog(out.string(), {}, 0, "test_1", nx, ny, image, mask,
                                    sigma, pix, cd, ref, pu, accepted, rejected);
            std::ifstream empty(out / "stamps/cat_Orig/test/test_1_orig.cat");
            require(accepted == 0 && std::getline(empty, header) && header == "# invalid astrometry" &&
                    !std::getline(empty, header), "rejected WCS left stale projected rows");
        }
    }
}

// ==========================================
// Function: Separate the source significance from the noise used for repairs
// Method: Use the same random draws with two fill levels. A 4.2-sigma
//         peak must survive both, while a distant hole scales with the fill.
// ==========================================
void checkSourceFill() {
    constexpr int n = 192, c = n / 2, side = LensingConfig::ns;
    std::vector<float> image(n * n);
    std::vector<int> weight(n * n, 1);
    for (int y = -1; y <= 1; ++y)
        for (int x = -1; x <= 1; ++x) image[(c + y) * n + c + x] = 2.2f;
    image[c * n + c] = 4.2f;
    weight[c * n + c + 18] = 0;
    // ==========================================
    // Function: Extract a source with a prescribed repair amplitude
    // Method: Freeze the RNG and check the surviving peak and its footprint.
    // ==========================================
    const auto extract = [&](double fill) {
        std::vector<float> stamp(side * side);
        int flag, imax, jmax, area;
        double peak, flux;
        NumericalRecipes::seedRandom(31757);
        SourceExtractor::checkSource(flag, stamp, n, n, image, weight, c+1, c+1, 1.,
            imax, jmax, peak, flux, area, {ImageProcessing::SourceAnchor::BlindPeak}, fill);
        require(flag > 0 && area == 9 && std::abs(peak - 4.2) < 1.e-6 && imax > 0,
                "a local fill level changed source detection or photometry");
        return stamp;
    };
    const auto a = extract(1.);
    const auto b = extract(1.15);
    constexpr int hole = side / 2 * side + side / 2 + 18;
    require(a[hole] != 0. && std::abs(b[hole] - 1.15 * a[hole]) < 1.e-6,
            "masked source pixel ignored the local target sigma");
}

} // namespace

// ==========================================
// Function: Run the science-path regressions in an isolated checkout test directory
// Method: Freeze the split-amplifier reader and exercise Stages 1, 3 and 5.
// ==========================================
int main(int argc, char** argv) {
    try {
        require(argc == 2, "provide a private test directory");
        auto config = makeDefaultRuntimeConfig();
        config.lensing.ccd_split = 2;
        config.lensing.deblending = 1;
        std::string error;
        require(applyRuntimeConfigText("[lensing]\next_cat=1\ndetection_sigma_type=2\nprojected_sigma_tau=0.01\n",
                                       "projection.ini",config,error), "configure projection shrinkage");
        require(RuntimeConfigStore::initialize(std::move(config),error), "freeze configuration");
        checkGeometry();
        checkGradients();
        checkStripes(547, 1001);
        checkStripes(544, 994);
        checkStripeEvidence();
        checkAnchors();
        checkProjectedSigma();
        checkBlanks();
        checkLocalBlanks();
        checkLocalNoiseCalibration();
        checkPlaneReuse();
        checkIslandOrder(argv[1]);
        checkDetectionSigma(argv[1]);
        checkSourceFill();
        checkFitWeights();
        checkSkyFit();
        checkVarianceGuard();
        checkMetadata(argv[1]);
        std::cout << "Main-process sky, FITS, source and PSF tests passed\n";
    } catch (const std::exception& ex) {
        std::cerr << ex.what() << '\n';
        return 1;
    }
    return 0;
}
