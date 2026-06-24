#include "mex.h"
#include <cmath>
#include <vector>
#include <random>
#include <omp.h>

// compute_bpositive_unbinned_mex(magnitudes, log10_factor, DelMc, nloop)
// NOTA: log10_factor DEVE essere log(10) ≈ 2.302585

void mexFunction(int nlhs, mxArray *plhs[],
                 int nrhs, const mxArray *prhs[])
{
    // ----------------------------------------------------
    // 1. Check input arguments
    // ----------------------------------------------------
    if (nrhs != 4)
        mexErrMsgIdAndTxt("compute_bpositive_unbinned_mex:inputs",
                          "Four inputs required: magnitudes, log10_factor, delta_Mth, nloop");
    if (nlhs != 4)
        mexErrMsgIdAndTxt("compute_bpositive_unbinned_mex:outputs",
                          "Four outputs required.");

    // Read inputs
    double* mags = mxGetPr(prhs[0]);
    mwSize N = mxGetNumberOfElements(prhs[0]);

    double log10_factor = mxGetScalar(prhs[1]);  // DEVE essere log(10)
    double DelMc        = mxGetScalar(prhs[2]);  // δM_th (unico parametro)
    int nloop           = (int) mxGetScalar(prhs[3]);

    // Costante C = 1/ln(10)
    const double C = 1.0 / log10_factor;  // = 1/ln(10) ≈ 0.4343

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
    // 2. Early exit
    // ----------------------------------------------------
    if (N < 2)
        return;

    // ----------------------------------------------------
    // 3. Compute diff(magnitudes) and filter by DelMc
    // ----------------------------------------------------
    std::vector<double> pdq;
    pdq.reserve(N);

    for (mwSize i = 0; i < N - 1; i++)
    {
        double d = mags[i+1] - mags[i];
        if (d >= DelMc)
            pdq.push_back(d);
    }

    int n_diff = (int) pdq.size();
    *out_n_diff = (double) n_diff;

    if (n_diff < 50)
        return;

    // ----------------------------------------------------
    // 4. dq = δm (differenze positive, SENZA sottrarre DelMc)
    // ----------------------------------------------------
    std::vector<double> dq = pdq;  // differenze grezze
    double sum = 0.0;

    for (int i = 0; i < n_diff; i++) {
        sum += dq[i];
    }

    double mean_dq = sum / n_diff;

    // ----------------------------------------------------
    // 5. Compute b_vde - EQUATION (15)
    //    b = (1/ln(10)) * 1/(<δm> - DelMc)
    // ----------------------------------------------------
    double denom = mean_dq - DelMc;

    if (denom <= 0.0)
        return;

    double b_vde = C / denom;  // usando C

    if (b_vde <= 0.0)
        return;

    *out_b_vde = b_vde;

    // ----------------------------------------------------
    // 6. BOOTSTRAP — PARALLEL
    // ----------------------------------------------------
    const int kp = n_diff;
    const int total = kp * nloop;

    // Random generator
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

    // Compute b-values for each bootstrap sample
    std::vector<double> bvals;
    bvals.reserve(nloop);

    for (int j = 0; j < nloop; j++)
    {
        double mdq = mean_bs[j];
        double denom_bs = mdq - DelMc;

        if (denom_bs > 0.0)
            bvals.push_back(C / denom_bs);  // usando C
    }

    // Bootstrap standard deviation
    if (!bvals.empty() && bvals.size() > 1) {
        double sumv = 0.0, sumv2 = 0.0;
        int M = (int)bvals.size();

        for (double v : bvals) {
            sumv  += v;
            sumv2 += v * v;
        }

        double mean = sumv / M;
        double var  = (sumv2 - mean*mean*M) / (M - 1);
        *out_b_std_boot = (var > 0.0) ? std::sqrt(var) : 0.0;
    }

    // ----------------------------------------------------
    // 7. THEORETICAL STD - Formula di Aki (1965)
    // ----------------------------------------------------
    if (n_diff > 1 && b_vde > 0) {
        *out_b_std_theo = b_vde / std::sqrt((double)n_diff);
    }
}