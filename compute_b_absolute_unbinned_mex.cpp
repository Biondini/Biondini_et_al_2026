#include "mex.h"
#include <cmath>
#include <vector>
#include <random>
#include <omp.h>

// compute_babsolute_unbinned_mex(magnitudes, log10_factor, DelMc, nloop)
// NOTA: log10_factor DEVE essere log(10) ≈ 2.302585

void mexFunction(int nlhs, mxArray *plhs[],
                 int nrhs, const mxArray *prhs[])
{
    if (nrhs != 4)
        mexErrMsgIdAndTxt("compute_babsolute_unbinned_mex:inputs", 
                          "Four inputs required: magnitudes, log10_factor, DelMc, nloop");
    if (nlhs != 4)
        mexErrMsgIdAndTxt("compute_babsolute_unbinned_mex:outputs", 
                          "Four outputs required.");

    // Inputs
    double* mags = mxGetPr(prhs[0]);
    mwSize N = mxGetNumberOfElements(prhs[0]);

    double log10_factor = mxGetScalar(prhs[1]);  // DEVE essere log(10)
    double DelMc        = mxGetScalar(prhs[2]);  // δM_th (unico parametro)
    int nloop           = (int) mxGetScalar(prhs[3]);

    // Costante C = 1/ln(10)
    const double C = 1.0 / log10_factor;  // = 1/ln(10) ≈ 0.4343

    // Outputs
    plhs[0] = mxCreateDoubleScalar(mxGetNaN()); // b_vde
    plhs[1] = mxCreateDoubleScalar(mxGetNaN()); // n_diff
    plhs[2] = mxCreateDoubleScalar(mxGetNaN()); // b_std_boot
    plhs[3] = mxCreateDoubleScalar(mxGetNaN()); // b_std_theo

    double* out_b_vde      = mxGetPr(plhs[0]);
    double* out_n_diff     = mxGetPr(plhs[1]);
    double* out_b_std_boot = mxGetPr(plhs[2]);
    double* out_b_std_theo = mxGetPr(plhs[3]);

    // Early exit
    if (N < 2) return;

    // --------------------------
    // Differences |M(i+1)-M(i)|, disjoint
    // --------------------------
    std::vector<double> pdiff;
    pdiff.reserve(N/2);

    for (mwSize i = 0; i < N-1; i += 2)
    {
        double d = std::abs(mags[i+1] - mags[i]);
        if (d >= DelMc - 1e-6)
            pdiff.push_back(d);
    }

    int n_diff = (int) pdiff.size();
    *out_n_diff = (double)n_diff;
    if (n_diff < 50) return;

    // --------------------------
    // dq = |δm| (differenze assolute, SENZA sottrarre DelMc)
    // --------------------------
    std::vector<double> dq = pdiff;
    double sum = 0.0;
    for (int i = 0; i < n_diff; i++)
    {
        sum += dq[i];
    }
    double mean_dq = sum / n_diff;

    // --------------------------
    // Compute b_vde - EQUATION (15)
    // b = (1/ln(10)) * 1/(<|δm|> - DelMc)
    // --------------------------
    double denom = mean_dq - DelMc;
    if (denom <= 0.0)
        return;

    double b_vde = C / denom;  // usando C
    if (!std::isfinite(b_vde) || b_vde <= 0.0)
        return;
    
    *out_b_vde = b_vde;

    // --------------------------
    // Bootstrap
    // --------------------------
    const int kp = n_diff;
    if (kp >= 1)
    {
        const int total = kp * nloop;
        std::vector<int> idx(total);

        std::random_device rd;
        std::mt19937 rng(rd());
        std::uniform_int_distribution<int> dist(0, kp-1);

        for (int i = 0; i < total; i++)
            idx[i] = dist(rng);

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

        // compute b-values for each bootstrap sample
        std::vector<double> bvals;
        bvals.reserve(nloop);

        for (int j = 0; j < nloop; j++)
        {
            double mdq = mean_bs[j];
            double denom_bs = mdq - DelMc;

            if (denom_bs > 0.0 && std::isfinite(denom_bs))
                bvals.push_back(C / denom_bs);  // usando C
        }

        if (!bvals.empty() && bvals.size() > 1)
        {
            double sumv = 0.0, sumv2 = 0.0;
            int M = (int)bvals.size();
            for (double v : bvals)
            {
                sumv  += v;
                sumv2 += v * v;
            }
            double mean = sumv / M;
            double var = (sumv2 - mean*mean*M) / (M - 1);  // varianza campionaria
            *out_b_std_boot = (var > 0.0) ? std::sqrt(var) : 0.0;
        }
    }

    // --------------------------
    // Theoretical STD - Formula di Aki (1965)
    // --------------------------
    if (n_diff > 1 && b_vde > 0)
    {
        *out_b_std_theo = b_vde / std::sqrt((double)n_diff);
    }
}