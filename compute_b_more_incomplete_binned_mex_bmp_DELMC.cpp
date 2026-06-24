#include "mex.h"
#include <cmath>
#include <vector>
#include <random>
#include <omp.h>

void mexFunction(int nlhs, mxArray *plhs[],
                 int nrhs, const mxArray *prhs[])
{
    if (nrhs != 8)  // <--- CAMBIATO DA 7 A 8
        mexErrMsgIdAndTxt("compute_b_more_incomplete_binned_mex:inputs",
                          "EIGHT inputs required: mags_bin, times_days, magnitude_bin, "
                          "max_successive_events, phiA_tau_sec, dtmax, DelMc, nloop.");  // <--- MODIFICATO

    if (nlhs != 4)
        mexErrMsgIdAndTxt("compute_b_more_incomplete_binned_mex:outputs",
                          "Four outputs required.");

    // ----------------------
    // Inputs
    // ----------------------
    double* mags_bin = mxGetPr(prhs[0]);
    double* times_days = mxGetPr(prhs[1]);
    double magnitude_bin = mxGetScalar(prhs[2]);
    int max_successive_events = (int)mxGetScalar(prhs[3]);
    double phiA_tau_sec = mxGetScalar(prhs[4]);
    double dtmax = mxGetScalar(prhs[5]);
    double DelMc = mxGetScalar(prhs[6]);  // <--- NUOVO PARAMETRO
    int nloop = (int)mxGetScalar(prhs[7]);  // <--- SPOSTATO A prhs[7]

    mwSize n_events = mxGetNumberOfElements(prhs[0]);
    double phiA_tau_days = phiA_tau_sec / 86400.0;

    // ----------------------
    // Outputs
    // ----------------------
    plhs[0] = mxCreateDoubleScalar(mxGetNaN());
    plhs[1] = mxCreateDoubleScalar(mxGetNaN());
    plhs[2] = mxCreateDoubleScalar(mxGetNaN());
    plhs[3] = mxCreateDoubleScalar(mxGetNaN());

    double* out_b    = mxGetPr(plhs[0]);
    double* out_pairs= mxGetPr(plhs[1]);
    double* out_boot = mxGetPr(plhs[2]);
    double* out_theo = mxGetPr(plhs[3]);

    if (n_events < 2) return;

    // ----------------------
    // Filtraggio PhiA
    // ----------------------
    std::vector<double> f_mags(n_events);
    std::vector<double> f_times(n_events);
    int filtered_count = 0;

    f_mags[0] = mags_bin[0];
    f_times[0] = times_days[0];
    filtered_count = 1;

    for (mwSize curr = 1; curr < n_events; curr++)
    {
        bool add_event = true;

        for (mwSize prev = curr - 1;; prev--)
        {
            double dt = times_days[curr] - times_days[prev];
            if (dt > phiA_tau_days) break;

            if (mags_bin[curr] < mags_bin[prev])
            {
                add_event = false;
                break;
            }

            if (prev == 0) break;
        }

        if (add_event)
        {
            f_mags[filtered_count]  = mags_bin[curr];
            f_times[filtered_count] = times_days[curr];
            filtered_count++;
        }
    }

    if (filtered_count < 2) return;

    // ----------------------
    // Call compute_b_more_positive_mex
    // ----------------------
    mxArray *inputs[6];
    
    inputs[0] = mxCreateDoubleMatrix(1, filtered_count, mxREAL);
    double *mp = mxGetPr(inputs[0]);
    for (int i = 0; i < filtered_count; i++) mp[i] = f_mags[i];

    inputs[1] = mxCreateDoubleMatrix(1, filtered_count, mxREAL);
    double *tp = mxGetPr(inputs[1]);
    for (int i = 0; i < filtered_count; i++) tp[i] = f_times[i];

    inputs[2] = mxCreateDoubleScalar(DelMc);           // <--- USATO IL PARAMETRO
    inputs[3] = mxCreateDoubleScalar((double)max_successive_events);
    inputs[4] = mxCreateDoubleScalar(dtmax);
    inputs[5] = mxCreateDoubleScalar((double)nloop);

    mxArray *outputs[4];
    mexCallMATLAB(4, outputs, 6, inputs, "compute_b_more_positive_mex");

    *out_b     = mxGetScalar(outputs[0]);
    *out_pairs = mxGetScalar(outputs[1]);
    *out_boot  = mxGetScalar(outputs[2]);
    *out_theo  = mxGetScalar(outputs[3]);

    // Cleanup
    for (int i = 0; i < 6; i++) mxDestroyArray(inputs[i]);
    for (int i = 0; i < 4; i++) mxDestroyArray(outputs[i]);
}