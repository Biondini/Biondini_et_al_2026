#include "mex.h"
#include <cmath>
#include <vector>
#include <random>
#include <omp.h>

// Compute babsolute with bootstrap and theoretical std
void mexFunction(int nlhs, mxArray *plhs[],
                 int nrhs, const mxArray *prhs[])
{
    if (nrhs != 4)
        mexErrMsgIdAndTxt("compute_babsolute_mex:inputs", "Four inputs required.");
    if (nlhs != 4)
        mexErrMsgIdAndTxt("compute_babsolute_mex:outputs", "Four outputs required.");

    // Inputs
    double* mags = mxGetPr(prhs[0]);
    mwSize N = mxGetNumberOfElements(prhs[0]);

    double log10_factor = mxGetScalar(prhs[1]);
    double DelMc        = mxGetScalar(prhs[2]);
    int nloop           = (int) mxGetScalar(prhs[3]);

    const double magnitude_bin = 0.1;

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

    for (mwSize i = 0; i < N-1; i ++) //i += 2
    {
        double d = std::abs(mags[i+1] - mags[i]);
        if (d >= DelMc - 1e-3)
            pdiff.push_back(d);
    }

    int n_diff = (int) pdiff.size();
    *out_n_diff = (double)n_diff;
    if (n_diff < 30) return;

    // dq
    std::vector<double> dq(n_diff);
    double sum = 0.0;
    for (int i = 0; i < n_diff; i++)
    {
        dq[i] = pdiff[i] - DelMc;
        sum += dq[i];
    }
    double mean_dq = sum / n_diff;

    // Compute b_vde
    double arg;
    if (DelMc > 0 + 1e-6)
        arg = (mean_dq + 0.1) / mean_dq;
    else
        arg = (0.1 + std::sqrt(4*0.05*0.05 + mean_dq*mean_dq)) / mean_dq;

    if (arg <= 0.0 || !std::isfinite(arg)) return;

    double b_vde = log10_factor * std::log(arg);
    if (!std::isfinite(b_vde) || b_vde <= 0.0) return;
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

        // compute b-values
        std::vector<double> bvals;
        bvals.reserve(nloop);

        for (int j = 0; j < nloop; j++)
        {
            double mdq = mean_bs[j];
            double arg_bs;
            if (DelMc > 0)
                arg_bs = (mdq + 0.1) / mdq;
            else
                arg_bs = (0.1 + std::sqrt(4*0.05*0.05 + mdq*mdq)) / mdq;

            if (arg_bs > 0.0 && std::isfinite(arg_bs))
                bvals.push_back(log10_factor * std::log(arg_bs));
        }

        if (!bvals.empty())
        {
            double sumv=0.0, sumv2=0.0;
            int M = (int)bvals.size();
            for (double v : bvals)
            {
                sumv  += v;
                sumv2 += v*v;
            }
            double mean = sumv / M;
            double var = (sumv2 / M) - (mean*mean);
            *out_b_std_boot = std::sqrt(var);
        }
    }

    // --------------------------
    // Theoretical std
    // --------------------------
    double number_of_pairs = (double)n_diff;
    double b_std_theo = mxGetNaN();

    if (DelMc > 0)
    {
        double cpar = std::pow(10.0, magnitude_bin * b_vde);
        double s = std::sqrt(cpar / number_of_pairs);
        double b1 = std::log((cpar + s)/(1.0 + s)) / (magnitude_bin * std::log(10.0));
        double b2 = std::log((cpar - s)/(1.0 - s)) / (magnitude_bin * std::log(10.0));
        b_std_theo = (b2 - b1)/2.0;
    }
    else
    {
        double av = magnitude_bin * std::log(10.0) * b_vde;
        double s = std::sqrt(std::cosh(av)/number_of_pairs);
        double c_plus  = 1.0/std::sinh(av) * (1.0 + s);
        double c_minus = 1.0/std::sinh(av) * (1.0 - s);
        double b1 = std::log((1.0 + std::sqrt(1.0 + c_plus*c_plus))/c_plus) / (std::log(10.0)*magnitude_bin);
        double b2 = std::log((1.0 + std::sqrt(1.0 + c_minus*c_minus))/c_minus) / (std::log(10.0)*magnitude_bin);
        b_std_theo = (b2 - b1)/2.0;
    }

    *out_b_std_theo = b_std_theo;
}
