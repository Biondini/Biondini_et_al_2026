#include "mex.h"
#include <cmath>
#include <vector>
#include <random>
#include <omp.h>

// compute_b_more_positive_mex(mags, times, DelMc, lmax, dtmax, nloop)
void mexFunction(int nlhs, mxArray *plhs[],
                 int nrhs, const mxArray *prhs[])
{
    if (nrhs != 6)
        mexErrMsgIdAndTxt("compute_b_more_positive_mex:inputs",
                          "Six inputs required: mags, times, DelMc, lmax, dtmax, nloop.");

    if (nlhs != 4)
        mexErrMsgIdAndTxt("compute_b_more_positive_mex:outputs",
                          "Four outputs required.");

    // ----------------------
    // INPUTS
    // ----------------------
    double* mags  = mxGetPr(prhs[0]);
    double* times = mxGetPr(prhs[1]);
    mwSize n = mxGetNumberOfElements(prhs[0]);

    double DelMc = mxGetScalar(prhs[2]);
    int lmax     = (int) mxGetScalar(prhs[3]);
    double dtmax = mxGetScalar(prhs[4]);     // <--- NEW
    int nloop    = (int) mxGetScalar(prhs[5]);

    const double magnitude_bin = 0.1;
    const double bin = 0.1;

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
    std::vector<double> differences;
    differences.reserve(n-1);

    double sum_dq = 0.0;
    int count = 0;

    // lmax corrected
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
            // ------------------------------------------
            // TIME WINDOW dtmax (requested by authors)
            // ------------------------------------------
            if (times[j] - times[i] > dtmax)
                break;

            double d = mags[j] - mags[i];

            if (d >= 0.0)
            {
                if (d >= DelMc - 1e-3)
                {
                    double dq = d - DelMc;
                    differences.push_back(dq);
                    sum_dq += dq;
                    count++;
                }
                break; // first positive only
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
    // B-VALUE
    // ----------------------
    double arg = 1.0 + bin / mean_dq;
    if (arg <= 0.0) return;

    double b_bmore = std::log(arg) / (bin * std::log(10.0));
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
            if (std::abs(mean_bs[j]) > 1e-12)
            {
                double arg_bs = 1.0 + bin / mean_bs[j];
                if (std::isfinite(arg_bs) && arg_bs > 0.0)
                    bvals.push_back(std::log(arg_bs) / (bin * std::log(10.0)));
            }
        }

        if (!bvals.empty())
        {
            double sumv = 0.0, sumv2 = 0.0;
            int M = bvals.size();

            for (double v : bvals)
            {
                sumv  += v;
                sumv2 += v*v;
            }

            double var = (sumv2 / M) - (sumv/M)*(sumv/M);
            *out_b_std_boot = (var > 0.0) ? std::sqrt(var) : 0.0;
        }
    }

    // ----------------------
    // THEORETICAL STD
    // ----------------------
    double c_parameter = std::pow(10.0, magnitude_bin * b_bmore);

    if (c_parameter > 0.0 && count > 0)
    {
        double s = std::sqrt(c_parameter / count);

        double denom1 = 1.0 + s;
        double denom2 = 1.0 - s;
        double num1 = c_parameter + s;
        double num2 = c_parameter - s;

        if (denom1 > 0.0 && denom2 > 0.0 &&
            num1 > 0.0 && num2 > 0.0)
        {
            double b1 = std::log(num1 / denom1) / (magnitude_bin * std::log(10.0));
            double b2 = std::log(num2 / denom2) / (magnitude_bin * std::log(10.0));
            *out_b_std_theo = (b2 - b1) / 2.0;
        }
    }
}
