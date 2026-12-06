// The lsoda_* benchmark cases of odepack_bench, run with libsoda-cxx
// (https://github.com/dilawar/libsoda-cxx), a C++ translation of LSODA.
//
//     libsoda_bench [--quick] [--min-time SECONDS] [--csv FILE] [FILTER]
//
// Built and run by bench/libsoda.sh (pixi run bench-libsoda; it is in a
// directory of its own, which fpm does not compile as a part of the
// examples). The problems,
// tolerances, initial values and end times are those of
// bench/odepack_bench.f90, and the output has the format of odepack_bench
// --csv (the same case names), for bench/compare.py.
//
// libsoda-cxx has only the internal full Jacobian (finite differences,
// JT = 2): the cases are those of odepack_bench that use it,
// lsoda_robertson_fd, lsoda_hires, lsoda_vdp1000 and lsoda_dense_fd, the
// same algorithm in both libraries (the same steps and evaluations). The
// cases with a user or banded Jacobian are not run.

// Every case integrates from t0 to tf with ITASK = 1, as odepack_bench does.
// libsoda-cxx has no MXSTEP option (the default is 500), so a return with
// ISTATE = -1 (too many steps) is continued with ISTATE = 2.
//
// The vector ATOL of lsoda_robertson and the counters (NST, NFE, NJE) are
// private members of the LSODA class, hence the #define below.

#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <functional>
#include <string>
#include <vector>

#define private public
#include "LSODA.h"
#undef private

namespace {

struct Problem {
    std::string name;
    size_t n;
    LSODA_ODE_SYSTEM_TYPE f;
    void* data;
    double rtol;
    std::vector<double> atol; // one element: scalar
    std::vector<double> y0;
    double tf;
};

struct Result {
    std::vector<double> y;
    size_t nst, nfe, nje;
};

Result integrate(const Problem& p)
{
    LSODA s;
    std::vector<double> y = p.y0, yout;
    double t = 0.0;
    int istate = 1;
    if (p.atol.size() > 1) {
        // lsoda_update sets the tolerances on the first call only (resize):
        // set the vector ATOL first (ITOL = 2 is the default)
        s.atol_.assign(1, 0.0);
        s.atol_.insert(s.atol_.end(), p.atol.begin(), p.atol.end());
    }
    for (;;) {
        s.lsoda_update(p.f, p.n, y, yout, &t, p.tf, &istate, p.data, p.rtol, p.atol[0]);
        std::copy(yout.begin() + 1, yout.end(), y.begin());
        if (istate == -1) {
            istate = 2;
        } else if (istate == 2 && t >= p.tf) {
            break;
        } else {
            std::fprintf(stderr, "%s: lsoda failed, istate = %d at t = %g\n", p.name.c_str(), istate, t);
            std::exit(1);
        }
    }
    return { y, s.nst, s.nfe, s.nje };
}

// -------------------------------------------------------------------------
// the problems (as in bench/odepack_bench.f90)

void robertson(double, double* y, double* d, void*)
{
    const double d1 = -0.04 * y[0] + 1.0e4 * y[1] * y[2];
    const double d3 = 3.0e7 * y[1] * y[1];
    d[0] = d1;
    d[1] = -d1 - d3;
    d[2] = d3;
}

void hires(double, double* y, double* d, void*)
{
    d[0] = -1.71 * y[0] + 0.43 * y[1] + 8.32 * y[2] + 0.0007;
    d[1] = 1.71 * y[0] - 8.75 * y[1];
    d[2] = -10.03 * y[2] + 0.43 * y[3] + 0.035 * y[4];
    d[3] = 8.32 * y[1] + 1.71 * y[2] - 1.12 * y[3];
    d[4] = -1.745 * y[4] + 0.43 * y[5] + 0.43 * y[6];
    d[5] = -280.0 * y[5] * y[7] + 0.69 * y[3] + 1.71 * y[4] - 0.43 * y[5] + 0.69 * y[6];
    d[6] = 280.0 * y[5] * y[7] - 1.81 * y[6];
    d[7] = -d[6];
}

void vdp1000(double, double* y, double* d, void*)
{
    const double mu = 1000.0;
    d[0] = y[1];
    d[1] = mu * (1.0 - y[0] * y[0]) * y[1] - y[0];
}

// dense: f = -lam (y - 1) + C g(y), g_i = y_i^2/(1 + y_i^2),
// lam_i = 10^(4 (i-1)/(n-1)), C_ij = sin(i + 2j)/n
struct Dense {
    size_t n;
    std::vector<double> lam, c, g; // c: column-major, as the Fortran
};

void dense(double, double* y, double* d, void* data)
{
    Dense& p = *static_cast<Dense*>(data);
    const size_t n = p.n;
    for (size_t i = 0; i < n; i++) {
        p.g[i] = y[i] * y[i] / (1.0 + y[i] * y[i]);
        d[i] = -p.lam[i] * (y[i] - 1.0);
    }
    for (size_t j = 0; j < n; j++) {
        const double gj = p.g[j];
        const double* cj = &p.c[j * n];
        for (size_t i = 0; i < n; i++)
            d[i] += cj[i] * gj;
    }
}

Dense make_dense(size_t n)
{
    Dense p { n, std::vector<double>(n), std::vector<double>(n * n), std::vector<double>(n) };
    for (size_t i = 1; i <= n; i++)
        p.lam[i - 1] = std::pow(10.0, 4.0 * double(i - 1) / double(n - 1));
    for (size_t j = 1; j <= n; j++)
        for (size_t i = 1; i <= n; i++)
            p.c[(j - 1) * n + (i - 1)] = std::sin(double(i + 2 * j)) / double(n);
    return p;
}

// -------------------------------------------------------------------------

double now()
{
    return std::chrono::duration<double>(std::chrono::steady_clock::now().time_since_epoch()).count();
}

} // namespace

int main(int argc, char** argv)
{
    bool quick = false;
    double min_time = -1.0;
    std::string csv, filter;
    for (int i = 1; i < argc; i++) {
        if (!std::strcmp(argv[i], "--quick"))
            quick = true;
        else if (!std::strcmp(argv[i], "--min-time") && i + 1 < argc)
            min_time = std::atof(argv[++i]);
        else if (!std::strcmp(argv[i], "--csv") && i + 1 < argc)
            csv = argv[++i];
        else
            filter = argv[i];
    }
    if (min_time < 0.0)
        min_time = quick ? 0.05 : 0.5;

    std::vector<size_t> dense_sizes = { 50, 100, 250 };
    if (quick)
        dense_sizes.resize(1);
    std::vector<Dense> dense_data;
    dense_data.reserve(dense_sizes.size());

    std::vector<Problem> cases;
    cases.push_back({ "lsoda_robertson_fd", 3, robertson, nullptr, 1.0e-4, { 1.0e-6, 1.0e-10, 1.0e-6 },
        { 1.0, 0.0, 0.0 }, 4.0e10 });
    cases.push_back({ "lsoda_hires", 8, hires, nullptr, 1.0e-6, { 1.0e-8 },
        { 1.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0057 }, 321.8122 });
    cases.push_back({ "lsoda_vdp1000", 2, vdp1000, nullptr, 1.0e-6, { 1.0e-6 }, { 2.0, 0.0 }, 3000.0 });
    for (size_t n : dense_sizes) {
        dense_data.push_back(make_dense(n));
        cases.push_back({ "lsoda_dense_fd", n, dense, &dense_data.back(), 1.0e-6, { 1.0e-6 },
            std::vector<double>(n, 0.0), 10.0 });
    }

    const char* header[] = { "libsoda-cxx (LSODA in C++), internal full Jacobian only",
#if defined(__clang__)
        "compiler: clang " __clang_version__,
#elif defined(__GNUC__)
        "compiler: GCC " __VERSION__,
#else
        "compiler: unknown",
#endif
        "real kind bits: 64" };
    for (const char* h : header)
        std::printf("# %s\n", h);
    std::printf("# minimum time per case: %.2e s\n\n", min_time);
    std::printf("%24s%8s%8s%12s%12s%9s%9s%9s%16s\n", "case", "n", "runs", "best (s)", "median (s)", "steps", "f",
        "jac", "checksum");
    FILE* out = nullptr;
    if (!csv.empty()) {
        out = std::fopen(csv.c_str(), "w");
        if (!out) {
            std::perror(csv.c_str());
            return 1;
        }
        for (const char* h : header)
            std::fprintf(out, "# %s\n", h);
        std::fprintf(out, "case,n,runs,best_s,median_s,steps,f_evaluations,jacobian_evaluations,checksum\n");
    }

    for (const Problem& p : cases) {
        const std::string label = p.name + "(" + std::to_string(p.n) + ")";
        if (label.find(filter) == std::string::npos)
            continue;
        std::vector<double> times;
        double total = 0.0;
        Result r;
        while (total < min_time || times.size() < 3) {
            const double t0 = now();
            r = integrate(p);
            times.push_back(now() - t0);
            total += times.back();
        }
        std::sort(times.begin(), times.end());
        const size_t m = times.size();
        const double best = times[0];
        const double median = m % 2 ? times[m / 2] : 0.5 * (times[m / 2 - 1] + times[m / 2]);
        double ss = 0.0;
        for (double v : r.y)
            ss += v * v;
        const double checksum = std::sqrt(ss / double(r.y.size()));
        std::printf("%24s%8zu%8zu%12.4e%12.4e%9zu%9zu%9zu%16.8e\n", label.c_str(), p.n, m, best, median, r.nst,
            r.nfe, r.nje, checksum);
        std::fflush(stdout);
        if (out)
            std::fprintf(out, "%s,%zu,%zu,%.5e,%.5e,%zu,%zu,%zu,%.10e\n", label.c_str(), p.n, m, best, median, r.nst,
                r.nfe, r.nje, checksum);
    }
    if (out)
        std::fclose(out);
    return 0;
}
