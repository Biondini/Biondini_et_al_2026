#include "mex.h"
#include <cmath>
#include <vector>
#include <random>
#include <algorithm>

// compute_bpositive_mex(magnitudes, log10_factor, DelMc, nloop)
// Ricalca ESATTAMENTE la funzione MATLAB

void mexFunction(int nlhs, mxArray *plhs[],
                 int nrhs, const mxArray *prhs[])
{
    // ----------------------------------------------------
    // 1. Check inputs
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
    double DelMc = mxGetScalar(prhs[2]);
    int nloop = (int)mxGetScalar(prhs[3]);

    const double magnitude_bin = 0.1;
    const double TOL = 1e-6;

    // Output inizializzati a NaN
    plhs[0] = mxCreateDoubleScalar(mxGetNaN());
    plhs[1] = mxCreateDoubleScalar(mxGetNaN());
    plhs[2] = mxCreateDoubleScalar(mxGetNaN());
    plhs[3] = mxCreateDoubleScalar(mxGetNaN());

    double* out_b_vde = mxGetPr(plhs[0]);
    double* out_n_diff = mxGetPr(plhs[1]);
    double* out_b_std_boot = mxGetPr(plhs[2]);
    double* out_b_std_theo = mxGetPr(plhs[3]);

    // ----------------------------------------------------
    // 2. Come MATLAB: se N < 2, return (output già NaN)
    // ----------------------------------------------------
    if (N < 2)
        return;

    // ----------------------------------------------------
    // 3. dm = diff(magnitudes)
    //    pdq = dm(dm >= DelMc - 1e-6)
    // ----------------------------------------------------
    std::vector<double> pdq;
    pdq.reserve(N);

    for (mwSize i = 0; i < N - 1; i++) {
        double d = mags[i + 1] - mags[i];
        if (d >= DelMc - TOL) {
            pdq.push_back(d);
        }
    }

    int n_diff = (int)pdq.size();
    *out_n_diff = (double)n_diff;

    if (n_diff < 30)
        return;

    // ----------------------------------------------------
    // 4. dq = pdq - DelMc
    //    mean_dq = mean(dq)
    // ----------------------------------------------------
    std::vector<double> dq(n_diff);
    double sum_dq = 0.0;

    for (int i = 0; i < n_diff; i++) {
        dq[i] = pdq[i] - DelMc;
        sum_dq += dq[i];
    }

    double mean_dq = sum_dq / n_diff;

    // ----------------------------------------------------
    // 5. arg = (mean_dq + 0.1) / mean_dq
    // ----------------------------------------------------
    double arg = (mean_dq + 0.1) / mean_dq;

    if (arg <= 0.0)
        return;

    double b_vde = log10_factor * std::log(arg);

    if (b_vde <= 0.0)
        return;

    *out_b_vde = b_vde;

    // ----------------------------------------------------
    // 6. BOOTSTRAP (come MATLAB)
    // ----------------------------------------------------
    int kp = n_diff;
    int total_indices = kp * nloop;

    // Genera indici casuali con replacement (come randi(kp, total, 1))
    std::random_device rd;
    std::mt19937 rng(rd());
    std::uniform_int_distribution<int> dist(0, kp - 1);

    std::vector<int> idx(total_indices);
    for (int i = 0; i < total_indices; i++) {
        idx[i] = dist(rng);
    }

    // sample_dq = dq(idx)  (come MATLAB)
    std::vector<double> sample_dq(total_indices);
    for (int i = 0; i < total_indices; i++) {
        sample_dq[i] = dq[idx[i]];
    }

    // Reshape implicito: kp righe, nloop colonne
    // mean_dq_bs = mean(sample_dq, 1)  (media per colonna)
    std::vector<double> mean_dq_bs(nloop, 0.0);
    for (int j = 0; j < nloop; j++) {
        double col_sum = 0.0;
        for (int i = 0; i < kp; i++) {
            col_sum += sample_dq[j * kp + i];
        }
        mean_dq_bs[j] = col_sum / kp;
    }

    // arg_bs = (mean_dq_bs + 0.1) ./ mean_dq_bs
    std::vector<double> arg_bs(nloop);
    for (int j = 0; j < nloop; j++) {
        arg_bs[j] = (mean_dq_bs[j] + 0.1) / mean_dq_bs[j];
    }

    // b_vals = log10_factor * log(arg_bs(valid))
    // dove valid = arg_bs > 0
    std::vector<double> b_vals;
    b_vals.reserve(nloop);

    for (int j = 0; j < nloop; j++) {
        if (arg_bs[j] > 0.0) {
            double b = log10_factor * std::log(arg_bs[j]);
            if (b > 0.0) {
                b_vals.push_back(b);
            }
        }
    }

    // b_std_boot = std(b_vals)  (deviazione standard con N-1)
    if (b_vals.size() >= 2) {
        double sum = 0.0, sum2 = 0.0;
        int M = (int)b_vals.size();
        for (double v : b_vals) {
            sum += v;
            sum2 += v * v;
        }
        double mean = sum / M;
        double var = (sum2 - sum * sum / M) / (M - 1);  // N-1 come MATLAB
        *out_b_std_boot = std::sqrt(var);
    } else if (b_vals.size() == 1) {
        *out_b_std_boot = 0.0;
    }

    // ----------------------------------------------------
    // 7. Theoretical std (IDENTICO a MATLAB)
    // ----------------------------------------------------
    double number_of_pairs = (double)n_diff;
    double c_parameter = std::pow(10.0, magnitude_bin * b_vde);

    double root_term = std::sqrt(c_parameter / number_of_pairs);

    double log10_const = magnitude_bin * std::log(10.0);
    double b1 = (1.0 / log10_const) *
                std::log((c_parameter + root_term) / (1.0 + root_term));

    double b2 = (1.0 / log10_const) *
                std::log((c_parameter - root_term) / (1.0 - root_term));

    *out_b_std_theo = (b2 - b1) * 0.5;
}