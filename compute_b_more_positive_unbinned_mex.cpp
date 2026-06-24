#include "mex.h"
#include <cmath>
#include <vector>
#include <random>
#include <omp.h>

// compute_b_more_positive_unbinned_mex(mags, times, DelMc, lmax, dtmax, nloop)
// NOTA: log10_factor NON è più necessario - usiamo direttamente 1/ln(10)

void mexFunction(int nlhs, mxArray *plhs[],
                 int nrhs, const mxArray *prhs[])
{
    if (nrhs != 6)
        mexErrMsgIdAndTxt("compute_b_more_positive_unbinned_mex:inputs",
                          "Six inputs required: mags, times, DelMc, lmax, dtmax, nloop.");

    if (nlhs != 4)
        mexErrMsgIdAndTxt("compute_b_more_positive_unbinned_mex:outputs",
                          "Four outputs required.");

    // ----------------------
    // INPUTS
    // ----------------------
    double* mags  = mxGetPr(prhs[0]);
    double* times = mxGetPr(prhs[1]);
    mwSize n = mxGetNumberOfElements(prhs[0]);

    double DelMc = mxGetScalar(prhs[2]);     // δM_th (unico parametro)
    int lmax     = (int) mxGetScalar(prhs[3]);
    double dtmax = mxGetScalar(prhs[4]);
    int nloop    = (int) mxGetScalar(prhs[5]);

    const double C = 1.0 / std::log(10.0);  // = 1/ln(10) ≈ 0.4343

    // ----------------------
    // OUTPUTS
    // ----------------------
    plhs[0] = mxCreateDoubleScalar(mxGetNaN()); // b_bmore
    plhs[1] = mxCreateDoubleScalar(mxGetNaN()); // count
    plhs[2] = mxCreateDoubleScalar(mxGetNaN()); // b_std_boot
    plhs[3] = mxCreateDoubleScalar(mxGetNaN()); // b_std_theo

    double* out_b_bmore    = mxGetPr(plhs[0]);
    double* out_count      = mxGetPr(plhs[1]);
    double* out_b_std_boot = mxGetPr(plhs[2]);
    double* out_b_std_theo = mxGetPr(plhs[3]);

    if (n < 2 || lmax < 1) return;

    // ----------------------
    // DIFFERENCES COLLECTION
    // ----------------------
    std::vector<double> differences;  // δm GREZZE (non corrette)
    differences.reserve(n-1);

    double sum_dq = 0.0;
    int count = 0;

    int actual_lmax = std::min(lmax, (int)n);

    // -----------------------------------------------------
    // MAIN LOOP: B-MORE-POSITIVE WITH TIME CONSTRAINT
    // -----------------------------------------------------
    for (int i = 0; i < (int)n-1; i++)
    {
        int jmax = i + actual_lmax;
        if (jmax >= (int)n) jmax = n - 1;

        for (int j = i + 1; j <= jmax; j++)
        {
            // Vincolo temporale (dtmax)
            if (times[j] - times[i] > dtmax)
                break;

            double d = mags[j] - mags[i];

            if (d >= 0.0)  // solo differenze positive
            {
                if (d >= DelMc)  // filtro con soglia DelMc
                {
                    // NON sottrarre DelMc! Salviamo la differenza grezza
                    differences.push_back(d);
                    sum_dq += d;
                    count++;
                }
                break; // prima positiva trovata
            }
        }
    }

    // ----------------------
    // CHECK MINIMUM SAMPLES
    // ----------------------
    if (count < 50) return;
    *out_count = (double)count;

    double mean_dq = sum_dq / count;
    if (std::abs(mean_dq) < 1e-12) return;

    // ----------------------
    // B-VALUE - EQUATION (16) for b-more-positive
    // b = (1/ln(10)) * 1/(<δm> - DelMc)
    // ----------------------
    double denom = mean_dq - DelMc;
    if (denom <= 0.0) return;

    double b_bmore = C / denom;  // C = 1/ln(10)
    if (!std::isfinite(b_bmore) || b_bmore <= 0.0) return;

    *out_b_bmore = b_bmore;

    // ----------------------
    // BOOTSTRAP
    // ----------------------
    int kp = count;
    if (kp > 0 && nloop > 0)
    {
        std::vector<int> idx(kp * nloop);
        std::random_device rd;
        std::mt19937 rng(rd());
        std::uniform_int_distribution<int> dist(0, kp-1);

        for (int i = 0; i < kp * nloop; i++)
            idx[i] = dist(rng);

        std::vector<double> mean_bs(nloop, 0.0);

        #pragma omp parallel for
        for (int j = 0; j < nloop; j++)
        {
            double s = 0.0;
            int base = j * kp;

            for (int i = 0; i < kp; i++)
                s += differences[idx[base + i]];

            mean_bs[j] = s / kp;
        }

        std::vector<double> bvals;
        bvals.reserve(nloop);

        for (int j = 0; j < nloop; j++)
        {
            double denom_bs = mean_bs[j] - DelMc;
            if (denom_bs > 0.0 && std::isfinite(denom_bs))
                bvals.push_back(C / denom_bs);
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

    // ----------------------
    // THEORETICAL STD - Formula di Aki (1965)
    // ----------------------
    if (count > 1 && b_bmore > 0)
    {
        *out_b_std_theo = b_bmore / std::sqrt((double)count);
    }
}