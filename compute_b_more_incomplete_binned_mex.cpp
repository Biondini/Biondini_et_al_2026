#include "mex.h"
#include <cmath>
#include <vector>
#include <random>
#include <omp.h>

// compute_b_more_incomplete_binned_mex
// Inputs: binned_magnitudes, event_times_days, magnitude_bin, max_successive_events, phiA_tau_seconds, nloop
// Outputs: b_value, number_of_pairs, b_std_boot, b_std_theo
void mexFunction(int nlhs, mxArray *plhs[],
                 int nrhs, const mxArray *prhs[])
{
    if (nrhs != 6)
        mexErrMsgIdAndTxt("compute_b_more_incomplete_binned_mex:inputs", "Six inputs required.");
    if (nlhs != 4)
        mexErrMsgIdAndTxt("compute_b_more_incomplete_binned_mex:outputs", "Four outputs required.");

    // ----------------------
    // Inputs
    // ----------------------
    double* mags_bin = mxGetPr(prhs[0]);
    double* times_days = mxGetPr(prhs[1]);
    double magnitude_bin = mxGetScalar(prhs[2]);
    int max_successive_events = (int)mxGetScalar(prhs[3]);
    double phiA_tau_sec = mxGetScalar(prhs[4]);
    int nloop = (int)mxGetScalar(prhs[5]);

    mwSize n_events = mxGetNumberOfElements(prhs[0]);
    double phiA_tau_days = phiA_tau_sec / 86400.0;

    // ----------------------
    // Outputs
    // ----------------------
    plhs[0] = mxCreateDoubleScalar(mxGetNaN());
    plhs[1] = mxCreateDoubleScalar(mxGetNaN());
    plhs[2] = mxCreateDoubleScalar(mxGetNaN());
    plhs[3] = mxCreateDoubleScalar(mxGetNaN());

    double* out_b = mxGetPr(plhs[0]);
    double* out_pairs = mxGetPr(plhs[1]);
    double* out_boot = mxGetPr(plhs[2]);
    double* out_theo = mxGetPr(plhs[3]);

    if (n_events < 2) return;

    // ----------------------
    // Filtraggio PhiA
    // ----------------------
    std::vector<double> f_mags(n_events, 0.0);
    std::vector<double> f_times(n_events, 0.0);
    int filtered_count = 0;

    f_mags[filtered_count] = mags_bin[0];
    f_times[filtered_count] = times_days[0];
    filtered_count++;

    for (mwSize curr_idx = 1; curr_idx < n_events; curr_idx++)
    {
        bool add_event = true;

        for (mwSize prev_idx = curr_idx - 1;; prev_idx--)
        {
            double dt = times_days[curr_idx] - times_days[prev_idx];
            if (dt > phiA_tau_days) break;
            if (mags_bin[curr_idx] < mags_bin[prev_idx])
            {
                add_event = false;
                break;
            }
            if (prev_idx == 0) break;
        }

        if (add_event)
        {
            if (filtered_count >= n_events) break;
            f_mags[filtered_count] = mags_bin[curr_idx];
            f_times[filtered_count] = times_days[curr_idx];
            filtered_count++;
        }
    }

    mwSize n_filtered = filtered_count;
    if (n_filtered < 2) return;

    // ----------------------
    // Calcolo differenze (senza controllo temporale)
    // ----------------------
    std::vector<double> differences;
    differences.reserve(n_filtered - 1);
    double sum_dmm = 0.0;
    int pair_count = 0;

    int actual_lmax = std::min(max_successive_events, (int)n_filtered); // usa tutti gli eventi rimasti se n_filtered < max_successive_events

    for (int i = 0; i < n_filtered - 1; i++)
    {
        int jmax = i + actual_lmax;
        if (jmax >= n_filtered) jmax = n_filtered - 1;

        for (int j = i + 1; j <= jmax; j++)
        {
            double dmm = f_mags[j] - f_mags[i];
            if (dmm >= 0.0)
            {
                pair_count++;
                sum_dmm += dmm;
                differences.push_back(dmm);
                break; // primo positivo
            }
        }
    }

    if (pair_count < 30) return;
    *out_pairs = (double)pair_count;

    double mean_dmm = sum_dmm / pair_count;
    if (mean_dmm <= 0.0) return;

    double arg = 1.0 + magnitude_bin / mean_dmm;
    if (arg <= 0.0) return;

    double b_value = std::log(arg) / (magnitude_bin * std::log(10.0));
    if (!std::isfinite(b_value) || b_value <= 0.0) return;
    *out_b = b_value;

    // ----------------------
    // Bootstrap
    // ----------------------
    int kp = (int)differences.size();
    if (kp < 1)
        *out_boot = mxGetNaN();
    else
    {
        std::vector<int> idx(kp * nloop);
        std::random_device rd;
        std::mt19937 rng(rd());
        std::uniform_int_distribution<int> dist(0, kp - 1);
        for (int i = 0; i < kp * nloop; i++) idx[i] = dist(rng);

        std::vector<double> mean_dq_bs(nloop, 0.0);

        #pragma omp parallel for
        for (int loop = 0; loop < nloop; loop++)
        {
            double sum = 0.0;
            int base = loop * kp;
            for (int i = 0; i < kp; i++)
            {
                int index = idx[base + i];
                if (index >= 0 && index < kp) sum += differences[index];
            }
            mean_dq_bs[loop] = sum / kp;
        }

        std::vector<double> b_vals;
        b_vals.reserve(nloop);
        for (int loop = 0; loop < nloop; loop++)
        {
            if (mean_dq_bs[loop] > 0.0)
            {
                double arg_bs = 1.0 + magnitude_bin / mean_dq_bs[loop];
                if (arg_bs > 0.0)
                    b_vals.push_back(std::log(arg_bs) / (magnitude_bin * std::log(10.0)));
            }
        }

        if (!b_vals.empty())
        {
            double sum_val = 0.0, sum_sq = 0.0;
            int M = (int)b_vals.size();
            for (double v : b_vals)
            {
                sum_val  += v;
                sum_sq += v*v;
            }
            double mean_val = sum_val / M;
            double variance = (sum_sq / M) - (mean_val*mean_val);
            *out_boot = (variance > 0.0) ? std::sqrt(variance) : 0.0;
        }
        else
            *out_boot = mxGetNaN();
    }

    // ----------------------
    // Std teorico
    // ----------------------
    double c_parameter = std::pow(10.0, magnitude_bin * b_value);
    if (c_parameter > 0.0 && pair_count > 0)
    {
        double s = std::sqrt(c_parameter / pair_count);
        double denom1 = 1.0 + s;
        double denom2 = 1.0 - s;
        double num1 = c_parameter + s;
        double num2 = c_parameter - s;

        if (denom1 > 0.0 && denom2 > 0.0 &&
            num1 > 0.0 && num2 > 0.0)
        {
            double b1 = std::log(num1 / denom1) / (magnitude_bin * std::log(10.0));
            double b2 = std::log(num2 / denom2) / (magnitude_bin * std::log(10.0));
            *out_theo = (b2 - b1) / 2.0;
        }
        else
            *out_theo = mxGetNaN();
    }
}
