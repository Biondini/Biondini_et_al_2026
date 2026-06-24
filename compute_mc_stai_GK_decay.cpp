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

// Calcola raggio di Gardner-Knopoff per una data magnitudo
inline double gardner_knopoff_radius(double M) {
    // Tabella originale Gardner & Knopoff (1974)
    const double M_table[12] = {2.5, 3.0, 3.5, 4.0, 4.5, 5.0, 5.5, 6.0, 6.5, 7.0, 7.5, 8.0};
    const double R_table[12] = {19.5, 22.5, 26.0, 30.0, 35.0, 40.0, 47.0, 54.0, 61.0, 70.0, 81.0, 94.0};
    
    if (M <= M_table[0]) {
        return R_table[0];  // Estrapolazione per M < 2.5
    } else if (M >= M_table[11]) {
        return R_table[11]; // Estrapolazione per M > 8.0
    } else {
        // Interpolazione lineare
        for (int i = 0; i < 11; i++) {
            if (M >= M_table[i] && M < M_table[i+1]) {
                double t = (M - M_table[i]) / (M_table[i+1] - M_table[i]);
                return R_table[i] + t * (R_table[i+1] - R_table[i]);
            }
        }
    }
    return R_table[0]; // Fallback
}

void mexFunction(int nlhs, mxArray *plhs[],
                 int nrhs, const mxArray *prhs[])
{
    // Modifica: ora nrhs deve essere 6 (time, mag, lat, lon, depth, Mthresh)
    if (nrhs != 6)
        mexErrMsgTxt("Usage: Mc = compute_mc_stai(time, mag, lat, lon, depth, Mthresh)");

    double* time  = mxGetPr(prhs[0]);
    double* mag   = mxGetPr(prhs[1]);
    double* lat   = mxGetPr(prhs[2]);
    double* lon   = mxGetPr(prhs[3]);
    double* depth = mxGetPr(prhs[4]);
    double Mthresh = mxGetScalar(prhs[5]);  // Soglia di magnitudo in input

    mwSize N = mxGetM(prhs[0]);

    // Output
    plhs[0] = mxCreateDoubleMatrix(N, 1, mxREAL);
    double* Mc = mxGetPr(plhs[0]);

    // Parametri
    const double G = 4.5;
    const double H = 0.75;

    // Precalcolo indici con magnitudo >= Mthresh (ora parametrico!)
    std::vector<mwSize> idx_mag_thresh;
    idx_mag_thresh.reserve(N);
    for (mwSize i = 0; i < N; i++)
        if (mag[i] >= Mthresh) idx_mag_thresh.push_back(i);

    // Precalcolo raggi Gardner-Knopoff per ogni evento selezionato
    std::vector<double> gk_radius;
    gk_radius.reserve(idx_mag_thresh.size());
    for (mwSize k = 0; k < idx_mag_thresh.size(); k++) {
        mwSize idx = idx_mag_thresh[k];
        gk_radius.push_back(gardner_knopoff_radius(mag[idx]));
    }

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

        // Loop su eventi con M >= Mthresh (antecedenti)
        for (mwSize k = 0; k < idx_mag_thresh.size(); k++) {

            mwSize idx = idx_mag_thresh[k];
            if (idx >= e) break;  // solo eventi antecedenti

            double dt = time_e - time[idx];
            if (dt <= 0) continue;

            // --- DISTANZA IPOCENTRALE 3D ---
            double d_km = ipocentral_distance_km(lat_e, lon_e, depth_e,
                                                  lat[idx], lon[idx], depth[idx]);

            // --- CONTROLLO RAGGIO GARDNER-KNOPOFF ---
            if (d_km > gk_radius[k]) continue;  // Fuori dal raggio di influenza

            // --- Termine di decadimento spaziale personalizzato ---
            double d_safe = std::max(d_km, 5.0);
            double decay = -(1.11 * log(d_safe / 5.0) + 0.00189 * (d_safe - 5.0));

            // --- Calcolo magnitude of completeness locale ---
            double Mc_i = mag[idx] - G - H * log10(dt) + decay;

            if (Mc_i > maxMc)
                maxMc = Mc_i;
        }

        Mc[e] = maxMc;
    }
}