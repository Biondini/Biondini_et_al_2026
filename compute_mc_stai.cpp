#include "mex.h"
#include <cmath>
#include <algorithm>
#include <vector>
#include <omp.h>

// Distanza ipocentrale 3D (km)
inline double ipocentral_distance_km(double lat1, double lon1, double depth1,
                                      double lat2, double lon2, double depth2) {
    const double R = 6371.0;
    const double deg2rad = M_PI / 180.0;

    // Conversione in radianti
    lat1 *= deg2rad;
    lon1 *= deg2rad;
    lat2 *= deg2rad;
    lon2 *= deg2rad;

    // Distanza epicentrale sulla sfera
    double dlat = lat2 - lat1;
    double dlon = lon2 - lon1;

    double a = sin(dlat/2) * sin(dlat/2)
             + cos(lat1) * cos(lat2) * sin(dlon/2) * sin(dlon/2);

    double epicentral_km = 2 * R * asin(sqrt(a));

    // Distanza verticale (differenza di profondità)
    double vertical_km = depth2 - depth1;

    // Distanza ipocentrale 3D (Pitagora)
    return sqrt(epicentral_km * epicentral_km + vertical_km * vertical_km);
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
    for (mwSize i = 0; i < N; i++)
        if (mag[i] >= 4.0) idx_mag4.push_back(i);

    // Inizializzazione a -inf
    #pragma omp parallel for
    for (mwSize i = 0; i < N; i++)
        Mc[i] = -mxGetInf();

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

            // --- Termine di decadimento spaziale personalizzato ---
            double d_safe = std::max(d_km, 5.0);  // satura a 5 km
            double decay = -(1.11 * log(d_safe / 5.0) + 0.00189 * (d_safe - 5.0));

            // --- Calcolo magnitude of completeness locale ---
            double Mc_i = mag[idx] - G - H * log10(dt) + decay;

            if (Mc_i > maxMc)
                maxMc = Mc_i;
        }

        Mc[e] = maxMc;
    }
}