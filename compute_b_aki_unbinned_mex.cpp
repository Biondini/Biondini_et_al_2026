#include "mex.h"
#include <vector>
#include <cmath>
#include <random>
#include <omp.h>

// compute_bvalue_aki_unbinned_mex(magnitudes, Mc_corr, aki_factor, nloop)
void mexFunction(int nlhs, mxArray *plhs[],
                 int nrhs, const mxArray *prhs[])
{
    if (nrhs != 4)  // <--- CAMBIATO DA 5 A 4
        mexErrMsgIdAndTxt("compute_bvalue_aki_unbinned_mex:inputs", 
                          "Four inputs required: magnitudes, Mc_corr, aki_factor, nloop.");
    if (nlhs != 3)
        mexErrMsgIdAndTxt("compute_bvalue_aki_unbinned_mex:outputs", 
                          "Three outputs required.");

    // ----------------------
    // Input
    // ----------------------
    double* mags = mxGetPr(prhs[0]);
    mwSize N = mxGetNumberOfElements(prhs[0]);
    double Mc_corr = mxGetScalar(prhs[1]);     // soglia di completezza
    double aki_factor = mxGetScalar(prhs[2]);  // = 1/ln(10) ≈ 0.4343
    int nloop = (int) mxGetScalar(prhs[3]);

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
    // b-value Aki per magnitudo continue
    // b = (1/ln(10)) / (<m> - Mc_corr)
    // ----------------------
    double mean_mag = 0.0;
    for (mwSize i = 0; i < N; i++)
        mean_mag += mags[i];
    mean_mag /= N;

    double denom = mean_mag - Mc_corr;  // <--- SENZA dM!
    if (denom <= 0) return;

    double b_aki = aki_factor / denom;  // aki_factor = 1/ln(10)
    *out_b_aki = b_aki;

    // ----------------------
    // Errore Shi & Bolt per magnitudo continue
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
            double denom_bs = mean_bs[j] - Mc_corr;  // <--- SENZA dM!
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

        if (valid_count > 1)  // <--- richiesto almeno 2 per std
        {
            double mean = sumv / valid_count;
            double var = (sumv2 - mean*mean*valid_count) / (valid_count - 1);  // varianza campionaria
            *out_b_std_boot = (var > 0.0) ? std::sqrt(var) : 0.0;
        }
    }
}