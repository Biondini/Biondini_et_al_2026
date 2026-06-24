#include "mex.h"
#include <cmath>
#include <algorithm>
#include <vector>
#include <omp.h>
#include <limits>

// Distanza ipocentrale 3D (km)
inline double ipocentral_distance_km(double lat1, double lon1, double depth1,
                                      double lat2, double lon2, double depth2) {
    const double R = 6371.0;
    const double deg2rad = M_PI / 180.0;

    lat1 *= deg2rad;
    lon1 *= deg2rad;
    lat2 *= deg2rad;
    lon2 *= deg2rad;

    double dlat = lat2 - lat1;
    double dlon = lon2 - lon1;

    double a = sin(dlat/2) * sin(dlat/2)
             + cos(lat1) * cos(lat2) * sin(dlon/2) * sin(dlon/2);

    double epicentral_km = 2 * R * asin(sqrt(a));
    double vertical_km = depth2 - depth1;

    return sqrt(epicentral_km * epicentral_km + vertical_km * vertical_km);
}

// Raggio Gardner-Knopoff
inline double gardner_knopoff_radius(double M) {
    const double M_table[] = {2.5, 3.0, 3.5, 4.0, 4.5, 5.0, 5.5, 6.0, 6.5, 7.0, 7.5, 8.0};
    const double R_table[] = {19.5, 22.5, 26.0, 30.0, 35.0, 40.0, 47.0, 54.0, 61.0, 70.0, 81.0, 94.0};
    
    const int n = 12;
    
    if (M <= M_table[0]) return R_table[0];
    if (M >= M_table[n-1]) return R_table[n-1];
    
    int i = 0;
    while (i < n-1 && M > M_table[i+1]) i++;
    
    double frac = (M - M_table[i]) / (M_table[i+1] - M_table[i]);
    return R_table[i] + frac * (R_table[i+1] - R_table[i]);
}

void mexFunction(int nlhs, mxArray *plhs[],
                 int nrhs, const mxArray *prhs[])
{
    if (nrhs != 5)
        mexErrMsgTxt("Usage: Mc = compute_mc_stai(time, mag, lat, lon, depth)");

    double* time  = mxGetPr(prhs[0]);
    double* mag   = mxGetPr(prhs[1]);
    double* lat   = mxGetPr(prhs[2]);
    double* lon   = mxGetPr(prhs[3]);
    double* depth = mxGetPr(prhs[4]);

    mwSize N = mxGetM(prhs[0]);

    // Output
    plhs[0] = mxCreateDoubleMatrix(N, 1, mxREAL);
    double* Mc = mxGetPr(plhs[0]);

    // Parametri
    const double G = 4.5;
    const double H = 0.75;

    // Precalcolo indici M>=4
    std::vector<mwSize> idx_mag4;
    idx_mag4.reserve(N);
    for (mwSize i = 0; i < N; i++) {
        if (mag[i] >= 4.0) {
            idx_mag4.push_back(i);
        }
    }

    // Inizializzazione a -inf
    #pragma omp parallel for
    for (mwSize i = 0; i < N; i++) {
        Mc[i] = -mxGetInf();
    }

    // LOOP PARALLELO ESTERNO
    #pragma omp parallel for schedule(dynamic)
    for (mwSize e = 1; e < N; e++) {

        double lat_e   = lat[e];
        double lon_e   = lon[e];
        double depth_e = depth[e];
        double time_e  = time[e];

        double maxMc = -mxGetInf();

        // Loop su eventi M>=4 (antecedenti)
        for (mwSize k = 0; k < idx_mag4.size(); k++) {

            mwSize idx = idx_mag4[k];
            if (idx >= e) break;  // solo eventi antecedenti

            double dt = time_e - time[idx];
            if (dt <= 0) continue;

            // --- DISTANZA IPOCENTRALE 3D ---
            double d_km = ipocentral_distance_km(lat_e, lon_e, depth_e,
                                                  lat[idx], lon[idx], depth[idx]);

            if (d_km <= 0) continue;

            // --- RAGGIO GARDNER-KNOPOFF PER QUESTO EVENTO ---
            double R_GK = gardner_knopoff_radius(mag[idx]);

            // --- CALCOLO Mc SOLO SE DENTRO RAGGIO GK ---
            if (d_km <= R_GK) {
                // Formula standard senza decadimento spaziale
                double Mc_i = mag[idx] - G - H * log10(dt);

                if (Mc_i > maxMc) {
                    maxMc = Mc_i;
                }
            }
        }

        Mc[e] = maxMc;
    }
}