#include "process_main/EmpiricalPSF.hpp"
#include <algorithm>
#include <array>
#include <cmath>
#include <iostream>
#include <stdexcept>
#include <vector>

namespace {
// Function: Generate a smooth asymmetric, spatially varying pixel-integrated PSF fixture.
// Method: A normalized narrow core and a displaced broad component change linearly
// with detector position. This exposes swapped axes and reversed pixel phase.
double truth(double u, double v, double x, double y) {
    const double fraction = 0.18 + 0.05*x - 0.04*y;
    const double a = std::exp(-0.5*(u*u/1.6/1.6 + v*v/2.0/2.0))/(1.6*2.0);
    const double b = std::exp(-0.5*((u-2)*(u-2)/2.2/2.2 + (v+1)*(v+1)/1.5/1.5))/(2.2*1.5);
    return ((1-fraction)*a + fraction*b)/(2*std::acos(-1.0));
}
// Function: Check a deterministic condition using an informative runtime failure.
// Method: Keep regression failures active even when the pipeline defines NDEBUG.
void require(bool ok, const char* message) {
    if (!ok) throw std::runtime_error(message);
}
}

// Function: Exercise selected-plane indexing, subpixel phases, spatial basis and rank failure.
// Method: Interleave deliberately unusable unselected stars with a noiseless grid of
// asymmetric stars. Compare normalized images at detector positions excluded from the fit.
int main() {
    constexpr int n = 64, nx = 2048, ny = 4096, side = EmpiricalPSF::side;
    std::vector<EmpiricalPSF::Candidate> stars;
    std::vector<float> pixels(50*n*n, -1.0f);
    for (int iy=0; iy<5; ++iy) {
        for (int ix=0; ix<5; ++ix) {
            const int s = iy*5+ix, plane = 2*s+1;
            const double x = (ix-2)*0.45, y = (iy-2)*0.45;
            stars.push_back({plane,(x+1)*nx/2,(y+1)*ny/2});
            const double cx = 32.0 + std::fmod(0.639*s,1.0)-0.5;
            const double cy = 32.0 + std::fmod(0.317*s,1.0)-0.5;
            for (int j=0; j<n; ++j) for (int i=0; i<n; ++i)
                pixels[(plane*n+j)*n+i] = 200.0 + 2.e5*truth(i-cx,j-cy,x,y);
        }
    }
    const auto fit = EmpiricalPSF::fit(pixels,nx,ny,stars);
    require(fit.status == "ok", "valid selected subset");
    require(fit.support.size()==stars.size() && fit.support[3][0]==stars[3].x &&
            fit.support[7][1]==stars[7].y,"support contains actually measured candidates");
    require(fit.coefficients.size()==static_cast<std::size_t>(side*side*10), "table dimensions");
    double maximum = 0;
    for (double x : {-0.71,0.23,0.68}) for (double y : {-0.51,0.35,0.83}) {
        const double f=0.18+0.05*x-0.04*y;
        std::array<double,10> p = {1,x,y,x*x,x*y,y*y,x*x*x,x*x*y,x*y*y,y*y*y};
        std::vector<double> model(side*side);
        double flux=0.0, xs=0.0, ys=0.0;
        for(int j=0; j<side; ++j) for(int i=0; i<side; ++i) {
            const int pixel=j*side+i;
            for(int t=0;t<10;++t) model[pixel] += p[t]*fit.coefficients[pixel*10+t];
            flux+=model[pixel]; xs+=(i-side/2)*model[pixel]; ys+=(j-side/2)*model[pixel];
        }
        require(std::abs(xs/flux)<0.02 && std::abs(ys/flux)<0.02,"moment centroid framing");
        double err=0.0, ref=0.0;
        for(int j=0; j<side; ++j) for(int i=0; i<side; ++i) {
            // Center the truth at its exact first moment (2f,-f).
            const double value=truth(i-side/2+2*f,j-side/2-f,x,y);
            err += std::pow(model[j*side+i]/flux-value,2);
            ref += value*value;
        }
        maximum=std::max(maximum,std::sqrt(err/ref));
    }
    require(maximum < 0.015, "independent detector positions");
    for (auto& star : stars) star.y=ny/2;
    require(EmpiricalPSF::fit(pixels,nx,ny,stars).status=="rank_deficient",
            "reject spatially collinear stars");
    stars.resize(7);
    require(EmpiricalPSF::fit(pixels,nx,ny,stars).status=="insufficient_stars",
            "reject unsupported cubic");
    std::cout << "25 stars, nine held-out detector positions: worst normalized PSF L2 error "
              << maximum << "\n";
}
