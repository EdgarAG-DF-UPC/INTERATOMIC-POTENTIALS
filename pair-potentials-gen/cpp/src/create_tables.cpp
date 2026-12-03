#include "bisection.hpp"
#include "TTS.hpp"
#include "SBMILL.hpp"

#include <iostream>
#include <fstream>
#include <string>
#include <vector>
#include <cmath>
#include <cstdio>
#include <iomanip>
#include <cstdlib>
#include <unistd.h>
#include <limits.h>

// L'objecte global tts_params ja està definit a TTS.cpp i declarat com a extern a TTS.hpp

// --- Funcions auxiliars de formatatge (equivalents a WRITE de Fortran) ---
std::string format_f8_6(double val) {
    char buf[32];
    std::snprintf(buf, sizeof(buf), "%8.6f", val);
    return std::string(buf);
}

std::string format_f5_3(double val) {
    char buf[32];
    std::snprintf(buf, sizeof(buf), "%5.3f", val);
    return std::string(buf);
}

std::string format_i3(int val) {
    char buf[32];
    std::snprintf(buf, sizeof(buf), "%3d", val);
    return std::string(buf);
}

std::string format_g0(float val) {
    char buf[64];
    std::snprintf(buf, sizeof(buf), "%.9g", val);
    return std::string(buf);
}

// --- Funcions auxiliars per trobar table2 (C++11/14) ---
bool existeix_fitxer(const std::string& ruta) {
    std::ifstream f(ruta.c_str());
    return f.good();
}

std::string directori_actual() {
    char buf[PATH_MAX];
    if (getcwd(buf, sizeof(buf)) != nullptr) {
        return std::string(buf);
    }
    return ".";
}

std::string trobar_table2(const std::string& arg_path = "") {
    if (!arg_path.empty() && existeix_fitxer(arg_path)) {
        return arg_path;
    }

    if (const char* env_p = std::getenv("TABLE2_PATH")) {
        std::string s_env(env_p);
        if (existeix_fitxer(s_env)) return s_env;
    }

    std::string dir = directori_actual();
    while (true) {
        std::string candidat1 = dir + "/table2e";
        if (existeix_fitxer(candidat1)) return candidat1;

        std::string candidat2 = dir + "/data/table2e";
        if (existeix_fitxer(candidat2)) return candidat2;

        std::size_t pos = dir.find_last_of('/');
        if (pos == std::string::npos || pos == 0) break;
        dir = dir.substr(0, pos);
    }

    return "table2e";
}

// --- Subrutines dels elements ---

void LITHIUM(std::ofstream& out114, double rmin, double rmax, double delr, const std::string& LABEL1, const std::string& LABEL2) {
    std::string r_min = format_f5_3(rmin);
    std::string r_max = format_f5_3(rmax);
    std::string Nbins = format_i3(static_cast<int>(std::lround((rmax - rmin) / delr)) + 1);

    tts_params.R_e = 11.47;
    tts_params.D_e = 7.36e-6;
    tts_params.Z_A = 2.0;
    tts_params.Z_B = 3.0;

    out114 << "# DATE: 2022-09-07 UNITS: metal CONTRIBUTOR: Edgar\n";
    out114 << "# Potencial per a interaccions Li-He (model TTS) scaled by a linear coupling parameter = " << LABEL2
           << " + Born-Mayer potential with A=12.483 eV, B=1 \\AA multiplied by a linear coupling parameter = " << LABEL1 << "\n";
    out114 << "\n";
    out114 << "SHENGTANG_LiHe\n";
    out114 << "N " << Nbins << " R " << r_min << " " << r_max << "\n";
    out114 << "\n";
}

void SODIUM(std::ofstream& out114) {
    tts_params.R_e = 11.85;
    tts_params.D_e = 6.96e-6;
    tts_params.Z_A = 2.0;
    tts_params.Z_B = 11.0;

    out114 << "# DATE: 2022-09-07 UNITS: metal CONTRIBUTOR: Edgar\n";
    out114 << "# Potencial per a interaccions Na-He (model TTS)\n";
    out114 << "\n";
    out114 << "SHENGTANG_NaHe\n";
    out114 << "N 750 R 0.02 15.00\n";
    out114 << "\n";
}

void POTASSIUM(std::ofstream& out114) {
    tts_params.R_e = 13.50;
    tts_params.D_e = 5.0e-6;
    tts_params.Z_A = 2.0;
    tts_params.Z_B = 19.0;

    out114 << "# DATE: 2022-09-07 UNITS: metal CONTRIBUTOR: Edgar\n";
    out114 << "# Potencial per a interaccions K-He (model TTS)\n";
    out114 << "\n";
    out114 << "SHENGTANG_KHe\n";
    out114 << "N 750 R 0.02 15.00\n";
    out114 << "\n";
}

void RUBIDIUM(std::ofstream& out114) {
    tts_params.R_e = 13.86;
    tts_params.D_e = 4.76e-6;
    tts_params.Z_A = 2.0;
    tts_params.Z_B = 37.0;

    out114 << "# DATE: 2022-09-07 UNITS: metal CONTRIBUTOR: Edgar\n";
    out114 << "# Potencial per a interaccions Rb-He (model TTS)\n";
    out114 << "\n";
    out114 << "SHENGTANG_RbHe\n";
    out114 << "N 750 R 0.02 15.00\n";
    out114 << "\n";
}

void CESIUM(std::ofstream& out114) {
    tts_params.R_e = 14.89;
    tts_params.D_e = 3.63e-6;
    tts_params.Z_A = 2.0;
    tts_params.Z_B = 55.0;

    out114 << "# DATE: 2022-09-07 UNITS: metal CONTRIBUTOR: Edgar\n";
    out114 << "# Potencial per a interaccions Cs-He (model TTS)\n";
    out114 << "\n";
    out114 << "SHENGTANG_CsHe\n";
    out114 << "N 750 R 0.02 15.00\n";
    out114 << "\n";
}

void HELIUM(std::ofstream& out114, double rmin, double rmax, double delr) {
    std::string r_min = format_f5_3(rmin);
    std::string r_max = format_f5_3(rmax);
    std::string Nbins = format_i3(static_cast<int>(std::lround((rmax - rmin) / delr)) + 1);

    tts_params.R_e = 5.608;
    tts_params.D_e = 3.482e-5;
    tts_params.Z_A = 2.0;
    tts_params.Z_B = 2.0;

    out114 << "# DATE: 2022-09-07 UNITS: metal CONTRIBUTOR: Edgar\n";
    out114 << "# Potencial per a interaccions He-He (model TTS)\n";
    out114 << "\n";
    out114 << "SHENGTANG_HeHe\n";
    out114 << "N " << Nbins << " R " << r_min << " " << r_max << "\n";
    out114 << "\n";
}

void TRITIUM(std::ofstream& out114, const std::string& e1, const std::string& e2, double rmin, double rmax, double delr) {
    std::string r_min = format_f5_3(rmin);
    std::string r_max = format_f5_3(rmax);
    std::string Nbins = format_i3(static_cast<int>(std::lround((rmax - rmin) / delr)) + 1);

    if (e1 == "T#" && e2 == "T#") {
        tts_params.R_e = 7.83;
        tts_params.D_e = 2.048e-5;
        tts_params.Z_A = 1.0;
        tts_params.Z_B = 1.0;

        out114 << "# DATE: 2024-10-01 UNITS: metal CONTRIBUTOR: Edgar\n";
        out114 << "# Potencial per a interaccions T-T (model TTS)\n";
        out114 << "\n";
        out114 << "SHENGTANG_HH\n";
        out114 << "N " << Nbins << " R " << r_min << " " << r_max << "\n";
        out114 << "\n";
    } else if (e1 == "T#" && e2 == "He") {
        tts_params.R_e = 6.66;
        tts_params.D_e = 2.256e-5;
        tts_params.Z_A = 1.0;
        tts_params.Z_B = 2.0;

        out114 << "# DATE: 2024-10-01 UNITS: metal CONTRIBUTOR: Edgar\n";
        out114 << "# Potencial per a interaccions T-He (model TTS)\n";
        out114 << "\n";
        out114 << "SHENGTANG_HHe\n";
        out114 << "N " << Nbins << " R " << r_min << " " << r_max << "\n";
        out114 << "\n";
    } else {
        std::cout << "... error ...\n";
        std::exit(1);
    }
}

void SLADEK(std::ofstream& out114, double rmin, double rmax, double delr, const std::string& LABEL1, const std::string& LABEL2) {
    std::string r_min = format_f5_3(rmin);
    std::string r_max = format_f5_3(rmax);
    std::string Nbins = format_i3(static_cast<int>(std::lround((rmax - rmin) / delr)) + 1);

    out114 << "# DATE: 2022-09-07 UNITS: metal CONTRIBUTOR: Edgar\n";
    out114 << "# Potencial Pb-He (model Sladek - dU[TQ]Z) scaled by a linear coupling parameter = " << LABEL2 << " + Born-Mayer potential with A=12.483 eV, B=1 \\AA multiplied by a linear coupling parameter = " << LABEL1;
    out114 << "\n";
    out114 << "SLADEK_PbHe\n";
    out114 << "N " << Nbins << " R " << r_min << " " << r_max << "\n";
    out114 << "\n";
};

// --- Subrutina principal WRITETABLE ---

void WRITETABLE(const std::string& spc1, const std::string& spc2, float fac1, float fac2, double rmin, double rmax, double delr) {
    std::string LABEL1 = format_f8_6(fac1);
    std::string LABEL2 = format_f8_6(fac2);

    std::ofstream out114("CPP_" + spc2 + spc1 + "_Born.table");
    if (!out114.is_open()) {
        std::cerr << "Error obrint el fitxer de sortida: CPP_" << spc2 + spc1 + "_Born.table\n";
        std::exit(1);
    }

    if (spc1 == "He") {
        if (spc2 == "Li") {
            tts_params.k = 2;
            LITHIUM(out114, rmin, rmax, delr, LABEL1, LABEL2);
        } else if (spc2 == "Na") {
            tts_params.k = 2;
            SODIUM(out114);
        } else if (spc2 == "K#") {
            tts_params.k = 2;
            POTASSIUM(out114);
        } else if (spc2 == "Rb") {
            tts_params.k = 2;
            RUBIDIUM(out114);
        } else if (spc2 == "Cs") {
            tts_params.k = 2;
            CESIUM(out114);
        } else if (spc2 == "He") {
            tts_params.k = 3;
            HELIUM(out114, rmin, rmax, delr);
        }
        else if (spc2 == "Pb") {
            SLADEK(out114, rmin, rmax, delr, LABEL1, LABEL2);
        }
    } else if (spc1 == "T#") {
        if (spc2 == "T#") {
            TRITIUM(out114, "T#", "T#", rmin, rmax, delr);
            tts_params.k = 1;
        } else if (spc2 == "He") {
            TRITIUM(out114, "T#", "He", rmin, rmax, delr);
            tts_params.k = 2;
        } else {
            std::cout << "... error ...\n";
            std::exit(1);
        }
    } else {
        std::cout << "ERROR: variable spc must be either He, T#, Li, Na, K#, Rb or Cs\n";
        std::exit(1);
    }

    int nsteps = static_cast<int>(std::lround((rmax - rmin) / delr));
    int idx = tts_params.k - 1; // Índex 0..2 per accedir als arrays de tts_params

    for (int i = 0; i <= nsteps; ++i) {
        char line[256];
        double r = rmin + static_cast<double>(i) * delr;
        float col2 = static_cast<float>(r);
        float col3 = 0.0f;
        float col4 = 0.0f;
        if (spc2 == "Pb" and spc1 == "He") {
            col3 = static_cast<float>(
                fac2*V_Sladek(r)*1e-6*27.211386245988 
                + fac1 * 12.483 * std::exp(-r / 1.)
            );
            col4 = static_cast<float>(
                -fac2*dV_Sladek(r) * 1e-6 * 27.211386245988/sbmill_params.a 
                + fac1 * 12.483 / 1. * std::exp(-r / 1.)
            );
            // std::snprintf(line, sizeof(line), "%10d\t%10.3f\t%s\t%s\n",
            //                 i, col2, format_g0(col3).c_str(), format_g0(col4).c_str());
            // out114 << line;
        } else{        
            double r0 = r / 0.5291772;

            double Us = UTTS_short(
                r0 / tts_params.R_e, 
                tts_params.a1[idx], 
                tts_params.a2[idx], 
                tts_params.a3[idx], 
                tts_params.alpha[idx]
            );
            double Ul = UTTS_long(
                r0 / tts_params.R_e, 
                tts_params.alpha[idx], 
                tts_params.lambda[idx], 
                tts_params.gamma[idx], 
                tts_params.b[idx], 
                tts_params.A[idx], 
                tts_params.c[idx]
            );
            double d_Us = DUTTS_short(
                r0 / tts_params.R_e, 
                tts_params.a1[idx], 
                tts_params.a2[idx], 
                tts_params.a3[idx], 
                tts_params.alpha[idx]
            );
            double d_Ul = DUTTS_long(
                r0 / tts_params.R_e, 
                tts_params.alpha[idx], 
                tts_params.lambda[idx], 
                tts_params.gamma[idx], 
                tts_params.b[idx], 
                tts_params.A[idx], 
                tts_params.c[idx]
            );

            // char line[256];
            if (i < 14) {
                r0 = (0.0 + 14.0 * delr) / 0.5291772;
                Us = UTTS_short(
                    r0 / tts_params.R_e,
                    tts_params.a1[idx], 
                    tts_params.a2[idx], 
                    tts_params.a3[idx], 
                    tts_params.alpha[idx]
                );
                Ul = UTTS_long(
                    r0 / tts_params.R_e, tts_params.alpha[idx], 
                    tts_params.lambda[idx], 
                    tts_params.gamma[idx], 
                    tts_params.b[idx], 
                    tts_params.A[idx], 
                    tts_params.c[idx]);
                d_Us = DUTTS_short(
                    r0 / tts_params.R_e, 
                    tts_params.a1[idx], 
                    tts_params.a2[idx], 
                    tts_params.a3[idx], 
                    tts_params.alpha[idx]);
                d_Ul = DUTTS_long(
                    r0 / tts_params.R_e, 
                    tts_params.alpha[idx], 
                    tts_params.lambda[idx], 
                    tts_params.gamma[idx], 
                    tts_params.b[idx], 
                    tts_params.A[idx], 
                    tts_params.c[idx]
                );

                double ener = (
                    (tts_params.Z_A * tts_params.Z_B / tts_params.R_e) * Us 
                    + tts_params.D_e * Ul
                ) * 27.2114;
                double force = (
                    (tts_params.Z_A * tts_params.Z_B / tts_params.R_e) * d_Us 
                    + tts_params.D_e * d_Ul
                ) * 27.2114 / tts_params.R_e / 0.5291772;

                // float col2 = static_cast<float>(r);
                col3 = static_cast<float>(
                    fac2 * (ener + force * static_cast<double>(i - 14) * delr) 
                    + fac1 * 12.483 * std::exp(-r / 1.0));
                col4 = static_cast<float>(
                    -fac2 * force 
                    + fac1 * 12.483 / 1.0 * std::exp(-r / 1.0)
                );

                // std::snprintf(line, sizeof(line), "%10d\t%10.3f\t%s\t%s\n",
                //             i, col2, format_g0(col3).c_str(), format_g0(col4).c_str());
            } else {
                // float col2 = static_cast<float>(r);
                col3 = static_cast<float>(
                    fac2 * ((tts_params.Z_A * tts_params.Z_B / tts_params.R_e) * Us 
                    + tts_params.D_e * Ul) * 27.2114 
                    + fac1 * 12.483 * std::exp(-r / 1.0)
                );
                col4 = static_cast<float>(
                    -fac2 * ((tts_params.Z_A * tts_params.Z_B / tts_params.R_e) * d_Us + tts_params.D_e * d_Ul) * 27.2114 / tts_params.R_e / 0.5291772 
                    + fac1 * 12.483 / 1.0 * std::exp(-r / 1.0)
                );

                // std::snprintf(line, sizeof(line), "%10d\t%10.3f\t%s\t%s\n",
                // i, col2, format_g0(col3).c_str(), format_g0(col4).c_str());
            }
            // out114 << line;
        }
        std::snprintf(line, sizeof(line), "%10d\t%10.3f\t%s\t%s\n",
        i, col2, format_g0(col3).c_str(), format_g0(col4).c_str());
        out114 << line;
    }

    if (LABEL1 == "0.000000") {
        double rs = 0.0;
        if (spc2 == "Pb" && spc1 == "He") {
            bisection(V_Sladek, 2.0, 7.5, 1e-4, rs);
            std::string r0s = format_f8_6(rs);
            std::cout << "V(r0=" << r0s << " Å;  " << spc1 << "-" << spc2 << ") = 0\n";
            std::cout << "V(Rmin=" << format_f8_6(sbmill_params.a) << " Å;  " << spc1 << "-" << spc2 << ") = V_min = "
                      << V_Sladek(sbmill_params.a) * 1e-6 * 27.211386245988 << " eV\n\n";
        } else {
            bisection(UTTS, 2.0, 7.5, 1e-4, rs);
            std::string r0s = format_f8_6(rs);
            std::cout << "V(r0=" << r0s << " Å;  " << spc1 << "-" << spc2 << ") = 0\n";

            bisection(dUTTS, 2.0, 8.0, 1e-4, rs);
            r0s = format_f8_6(rs);

            std::cout << "V(Rmin=" << r0s << " Å;  " << spc1 << "-" << spc2 << ") = V_min = "
                      << UTTS(rs) * 27.2114 << " eV\n";
            std::cout << "( Re = " << tts_params.R_e * 0.5291772 << " Å )\n";
            std::cout << "( De = " << tts_params.D_e * 27.2114 << " eV )\n\n";
        }
    }
}

int main(int argc, char* argv[]) {
    std::string VAR;

    std::string table_path = trobar_table2(argc > 1 ? argv[1] : "");
    std::ifstream in14(table_path);

    if (!in14.is_open()) {
        std::cerr << "Error obrint el fitxer: " << table_path << '\n';
        return 1;
    }

    // Saltem les dues primeres línies de capçalera
    std::string dummy_line;
    std::getline(in14, dummy_line);
    std::getline(in14, dummy_line);

    // Llegim a índexs 0, 1, 2 (equivalents a 1, 2, 3 de Fortran)
    in14 >> VAR >> tts_params.a1[0]     >> tts_params.a1[1]     >> tts_params.a1[2];
    in14 >> VAR >> tts_params.a2[0]     >> tts_params.a2[1]     >> tts_params.a2[2];
    in14 >> VAR >> tts_params.a3[0]     >> tts_params.a3[1]     >> tts_params.a3[2];
    in14 >> VAR >> tts_params.alpha[0]  >> tts_params.alpha[1]  >> tts_params.alpha[2];
    in14 >> VAR >> tts_params.lambda[0] >> tts_params.lambda[1] >> tts_params.lambda[2];
    in14 >> VAR >> tts_params.gamma[0]  >> tts_params.gamma[1]  >> tts_params.gamma[2];
    in14 >> VAR >> tts_params.b[0]      >> tts_params.b[1]      >> tts_params.b[2];
    in14 >> VAR >> tts_params.A[0]      >> tts_params.A[1]      >> tts_params.A[2];

    // Llegim c(2*n) desplaçat: c[2*n - 6] -> 6->0, 8->2, 10->4, 12->6, 14->8, 16->10
    in14 >> VAR >> tts_params.c[0][0]  >> tts_params.c[1][0]  >> tts_params.c[2][0];  // C6
    in14 >> VAR >> tts_params.c[0][2]  >> tts_params.c[1][2]  >> tts_params.c[2][2];  // C8
    in14 >> VAR >> tts_params.c[0][4]  >> tts_params.c[1][4]  >> tts_params.c[2][4];  // C10
    in14 >> VAR >> tts_params.c[0][6]  >> tts_params.c[1][6]  >> tts_params.c[2][6];  // C12
    in14 >> VAR >> tts_params.c[0][8]  >> tts_params.c[1][8]  >> tts_params.c[2][8];  // C14
    in14 >> VAR >> tts_params.c[0][10] >> tts_params.c[1][10] >> tts_params.c[2][10]; // C16
    in14.close();

    std::string spc1, spc2;
    float FACTOR1, FACTOR2;
    double rmin, rmax, delr;

    while (true) {
        std::cin >> spc1 >> spc2 >> FACTOR1 >> FACTOR2 >> rmin >> rmax >> delr;

        if (std::cin.eof()) {
            std::cout << "... end of file ...\n";
            break;
        }
        if (std::cin.fail()) {
            std::cout << "... something went wrong ...\n";
            std::cin.clear();
            std::string skip;
            std::getline(std::cin, skip);
            continue;
        }

        if (spc1.size() > 2) spc1 = spc1.substr(0, 2);
        if (spc2.size() > 2) spc2 = spc2.substr(0, 2);

        std::cout << spc1 << " " << spc2 << " " << FACTOR1 << " " << FACTOR2 << " "
                  << rmin << " " << rmax << " " << delr << "\n";

        WRITETABLE(spc1, spc2, FACTOR1, FACTOR2, rmin, rmax, delr);
    }

    return 0;
}
