#include "mex.h"
#include <cmath>
#include <vector>
#include <random>
#include <omp.h>

// compute_bpositive_mex(magnitudes, log10_factor, DelMc, nloop)

void mexFunction(int nlhs, mxArray *plhs[],
                 int nrhs, const mxArray *prhs[])
{
    // ----------------------------------------------------
    // 1. Check input arguments
    // ----------------------------------------------------
    if (nrhs != 4)
        mexErrMsgIdAndTxt("compute_bpositive_mex:inputs",
                          "Four inputs required.");
    if (nlhs != 4)
        mexErrMsgIdAndTxt("compute_bpositive_mex:outputs",
                          "Four outputs required.");

    // Read inputs
    double* mags = mxGetPr(prhs[0]);
    mwSize N = mxGetNumberOfElements(prhs[0]);

    double log10_factor = mxGetScalar(prhs[1]);
    double DelMc        = mxGetScalar(prhs[2]);
    int nloop           = (int) mxGetScalar(prhs[3]);

    const double magnitude_bin = 0.1;

    // Create outputs
    plhs[0] = mxCreateDoubleScalar(mxGetNaN()); // b_vde
    plhs[1] = mxCreateDoubleScalar(mxGetNaN()); // n_diff
    plhs[2] = mxCreateDoubleScalar(mxGetNaN()); // b_std_boot
    plhs[3] = mxCreateDoubleScalar(mxGetNaN()); // b_std_theo

    double* out_b_vde      = mxGetPr(plhs[0]);
    double* out_n_diff     = mxGetPr(plhs[1]);
    double* out_b_std_boot = mxGetPr(plhs[2]);
    double* out_b_std_theo = mxGetPr(plhs[3]);

    // ----------------------------------------------------
    // 2. Early exit like MATLAB
    // ----------------------------------------------------
    if (N < 2)
        return;

    // ----------------------------------------------------
    // 3. Compute diff(magnitudes) and filter pdq
    // ----------------------------------------------------
    std::vector<double> pdq;
    pdq.reserve(N);

    for (mwSize i = 0; i < N - 1; i++)
    {
        double d = mags[i+1] - mags[i];
        if (d >= DelMc - 1e-6)
            pdq.push_back(d);
    }

    int n_diff = (int) pdq.size();
    *out_n_diff = (double) n_diff;

    if (n_diff < 50)
        return;

    // ----------------------------------------------------
    // 4. dq = pdq - DelMc, compute mean_dq
    // ----------------------------------------------------
    std::vector<double> dq(n_diff);
    double sum = 0.0;

    for (int i = 0; i < n_diff; i++) {
        dq[i] = pdq[i] - DelMc;
        sum += dq[i];
    }

    double mean_dq = sum / n_diff;

    // ----------------------------------------------------
    // 5. Compute b_vde
    // ----------------------------------------------------
    double arg = (mean_dq + 0.1) / mean_dq;

    if (arg <= 0.0)
        return;

    double b_vde = log10_factor * std::log(arg);

    if (b_vde <= 0.0)
        return;

    *out_b_vde = b_vde;

    // ----------------------------------------------------
    // 6. BOOTSTRAP (heavy part) — PARALLEL
    // ----------------------------------------------------
    const int kp = n_diff;
    const int total = kp * nloop;

    // Random generator (fast)
    std::random_device rd;
    std::mt19937 rng(rd());
    std::uniform_int_distribution<int> dist(0, kp - 1);

    // Pre-generate random indices
    std::vector<int> idx(total);
    for (int i = 0; i < total; i++)
        idx[i] = dist(rng);

    // Compute mean_dq_bs for each bootstrap loop
    std::vector<double> mean_bs(nloop, 0.0);

    #pragma omp parallel for
    for (int j = 0; j < nloop; j++)
    {
        double s = 0.0;
        int base = j * kp;
        for (int i = 0; i < kp; i++)
            s += dq[idx[base + i]];
        mean_bs[j] = s / kp;
    }

    // Now compute arg_bs and valid b-values
    std::vector<double> bvals;
    bvals.reserve(nloop);

    for (int j = 0; j < nloop; j++)
    {
        double mdq = mean_bs[j];
        double arg_bs = (mdq + 0.1) / mdq;

        if (arg_bs > 0.0)
            bvals.push_back(log10_factor * std::log(arg_bs));
    }

    // Standard deviation of bootstrap
    if (!bvals.empty()) {
        double sumv = 0.0, sumv2 = 0.0;
        int M = (int)bvals.size();

        for (double v : bvals) {
            sumv  += v;
            sumv2 += v * v;
        }

        double mean = sumv / M;
        double var  = (sumv2 / M) - (mean * mean);
        *out_b_std_boot = std::sqrt(var);
    }

    // ----------------------------------------------------
    // 7. THEORETICAL STD
    // ----------------------------------------------------
    double number_of_pairs = (double)n_diff;
    double c_parameter = std::pow(10.0, magnitude_bin * b_vde);

    double root_term = std::sqrt(c_parameter / number_of_pairs);

    double b1 = (1.0 / (magnitude_bin * std::log(10.0))) *
                std::log((c_parameter + root_term) / (1.0 + root_term));

    double b2 = (1.0 / (magnitude_bin * std::log(10.0))) *
                std::log((c_parameter - root_term) / (1.0 - root_term));

    *out_b_std_theo = (b2 - b1) * 0.5;
}
