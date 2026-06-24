#include "mex.h"
#include <vector>
#include <cmath>
#include <random>
#include <omp.h>

// compute_bvalue_aki_mex(magnitudes, Mc_corr, dM, aki_factor, nloop)
void mexFunction(int nlhs, mxArray *plhs[],
                 int nrhs, const mxArray *prhs[])
{
    if (nrhs != 5)
        mexErrMsgIdAndTxt("compute_bvalue_aki_mex:inputs", "Five inputs required.");
    if (nlhs != 3)
        mexErrMsgIdAndTxt("compute_bvalue_aki_mex:outputs", "Three outputs required.");

    // ----------------------
    // Input
    // ----------------------
    double* mags = mxGetPr(prhs[0]);
    mwSize N = mxGetNumberOfElements(prhs[0]);
    double Mc_corr = mxGetScalar(prhs[1]);
    double dM = mxGetScalar(prhs[2]);
    double aki_factor = mxGetScalar(prhs[3]);
    int nloop = (int) mxGetScalar(prhs[4]);

    // ----------------------
    // Output iniziale
    // ----------------------
    plhs[0] = mxCreateDoubleScalar(mxGetNaN()); // b_aki
    plhs[1] = mxCreateDoubleScalar(mxGetNaN()); // b_std_boot
    plhs[2] = mxCreateDoubleScalar(mxGetNaN()); // sigma_b_shi

    double* out_b_aki       = mxGetPr(plhs[0]);
    double* out_b_std_boot  = mxGetPr(plhs[1]);
    double* out_sigma_b_shi = mxGetPr(plhs[2]);

    if (N < 100) return;

    // ----------------------
    // b-value Aki
    // ----------------------
    double mean_mag = 0.0;
    for (mwSize i = 0; i < N; i++)
        mean_mag += mags[i];
    mean_mag /= N;

    double denom = mean_mag - (Mc_corr - dM/2);
    if (denom <= 0) return;

    double b_aki = aki_factor / denom;
    *out_b_aki = b_aki;

    // ----------------------
    // Errore Shi & Bolt
    // ----------------------
    double ss = 0.0;
    for (mwSize i = 0; i < N; i++)
        ss += (mags[i] - mean_mag) * (mags[i] - mean_mag);
    double sigma_b_shi = (b_aki * b_aki) * std::log(10.0) * std::sqrt(ss / (N * (N - 1)));
    *out_sigma_b_shi = sigma_b_shi;

    // ----------------------
    // Bootstrap
    // ----------------------
    if (N >= 1 && nloop > 0)
    {
        std::vector<int> idx(N * nloop);
        std::random_device rd;
        std::mt19937 rng(rd());
        std::uniform_int_distribution<int> dist(0, N-1);

        for (int i = 0; i < N * nloop; i++)
            idx[i] = dist(rng);

        std::vector<double> mean_bs(nloop, 0.0);

        #pragma omp parallel for
        for (int j = 0; j < nloop; j++)
        {
            double s = 0.0;
            int base = j * N;
            for (mwSize i = 0; i < N; i++)
                s += mags[idx[base + i]];
            mean_bs[j] = s / N;
        }

        std::vector<double> b_vals_bs(nloop, NAN);
        for (int j = 0; j < nloop; j++)
        {
            double denom_bs = mean_bs[j] - (Mc_corr - dM/2);
            if (denom_bs > 0.0)
                b_vals_bs[j] = aki_factor / denom_bs;
        }

        // std dev
        double sumv = 0.0, sumv2 = 0.0;
        int valid_count = 0;
        for (int j = 0; j < nloop; j++)
        {
            if (std::isfinite(b_vals_bs[j]))
            {
                sumv  += b_vals_bs[j];
                sumv2 += b_vals_bs[j] * b_vals_bs[j];
                valid_count++;
            }
        }

        if (valid_count > 0)
        {
            double mean = sumv / valid_count;
            double var  = (sumv2 / valid_count) - (mean*mean);
            *out_b_std_boot = std::sqrt(var);
        }
    }
}
