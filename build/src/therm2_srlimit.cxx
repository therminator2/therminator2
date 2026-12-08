/********************************************************************************
 *                                                                              *
 *             THERMINATOR 2: THERMal heavy-IoN generATOR 2                     *
 *                                                                              *
 * Version:                                                                     *
 *      Release, 2.0.3, 1 February 2011                                         *
 *                                                                              *
 * Authors:                                                                     *
 *      Mikolaj Chojnacki   (Mikolaj.Chojnacki@ifj.edu.pl)                      *
 *      Adam Kisiel         (kisiel@if.pw.edu.pl)                               *
 *      Wojciech Broniowski (Wojciech.Broniowski@ifj.edu.pl)                    *
 *      Wojciech Florkowski (Wojciech.Florkowski@ifj.edu.pl)                    *
 *                                                                              *
 * Project homepage:                                                            *
 *      http://therminator2.ifj.edu.pl/                                         *
 *                                                                              *
 * For the detailed description of the program and further references           *
 * to the description of the model please refer to                              *
 * http://arxiv.org/abs/1102.0273                                               *
 *                                                                              *
 * This code can be freely used and redistributed. However if you decide to     *
 * make modifications to the code, please, inform the authors.                  *
 * Any publication of results obtained using this code must include the         *
 * reference to arXiv:1102.0273 and the published version of it, when           *
 * available.                                                                   *
 *                                                                              *
 ********************************************************************************/

// Region of the (H, delta) plane of the Siemens-Rasmussen model (Model_SR) in which the required multiplicity of
// primordial protons (protons_req) needs a flow faster than light.
//
// The flow velocity at the radius r and the polar angle theta is tanh(H r) sqrt(1 + delta cos(2 theta)): it reaches
// c at R_max = atanh(1 / sqrt(1 + |delta|)) / H, Model_SR::GetMaxR(). For A = 0 (freeze-out at a constant time), the
// integral of Model_SR::GetIntegrand over the momenta at a point of the source is gamma n_0, with n_0 the density in
// the rest frame of the fluid, so the multiplicity in a source of radius R is
//   N(R) = (1 - eps) sqrt(1 + eps) n_0 2 pi int_0^R r^2 dr int_0^pi sin(theta) gamma(r, theta) dtheta.
// gamma diverges at R_max only at one angle, where the integral stays finite: the multiplicity has an upper bound
// N(R_max), which scales like 1/H^3. Above H_c(delta) = H (N(R_max) / protons_req)^(1/3) the required multiplicity
// is not reached below the speed of light, and Integrator::AdjustRadius stops the program (before that limit was
// checked, the integrand became NaN).
//
// Usage: therm2_srlimit [SR.ini] [-share <dir>] [-H <min>:<max>:<step>] [-delta <min>:<max>:<step>]
// The thermodynamic parameters (Temperature, MuB, MuI, MuS, MuC, GammaS), protons_req, eps and the point (H, del)
// checked first are read from the model file (default fomodel/SR.ini); the particle data from <dir>/particles.data
// (default share/). The program prints the parameters at that point, H_c for each delta, and a map of the grid.

#include <cstdio>
#include <cstdlib>
#include <vector>
#include <TMath.h>
#include <TString.h>
#include "THGlobal.h"
#include "Configurator.h"
#include "Parser.h"
#include "ParticleDB.h"
#include "ParticleType.h"
#include "Thermodynamics.h"

using namespace TMath;

namespace {

    // Density of a particle species in the rest frame of the fluid [GeV^3], with the statistics, the degeneracy
    // and the fugacity of Model_SR::GetIntegrand; the momentum is p = zeta / (1 - zeta) as there
    double RestFrameDensity(ParticleType *aType, Thermodynamics *aThermo)
    {
        double tSpin = aType->GetSpin();
        double tGs = 2 * tSpin + 1;
        double tStatistics = ((tSpin - static_cast<int>(tSpin)) < 0.01 ? -1.0 : +1.0);
        double tT = aThermo->GetTemperature();
        double tUpsilon = Power(aThermo->GetGammaS(), aType->GetNumberS() + aType->GetNumberAS())
            * Exp(aThermo->GetChemicalPotential(aType) / tT);
        double tM = aType->GetMass();
        const int kN = 200000;
        double tSum = 0;
        for (int i = 0; i < kN; i++) {
            double tZet = (i + 0.5) / kN;
            double tP = tZet / (1 - tZet);
            double tDPdZet = 1 / ((1 - tZet) * (1 - tZet));
            tSum += tP * tP / (Exp(Hypot(tM, tP) / tT) / tUpsilon + tStatistics) * tDPdZet / kN;
        }
        return tGs / (8 * Pi() * Pi() * Pi()) * 4 * Pi() * tSum;
    }

    // Largest H r at which the flow is slower than light everywhere: infinite for delta = 0
    double MaxX(double aDelta)
    {
        return aDelta == 0 ? Infinity() : ATanH(1 / Sqrt(1 + Abs(aDelta)));
    }

    // int_0^pi sin(theta) gamma dtheta at H r = aX; the integrable singularity at aX = MaxX is avoided by the
    // midpoint rule
    double AngularIntegral(double aX, double aDelta)
    {
        const int kN = 2000;
        double tV2 = TanH(aX) * TanH(aX);
        double tSum = 0;
        for (int i = 0; i < kN; i++) {
            double tTheta = (i + 0.5) * Pi() / kN;
            double tArg = 1 - (1 + aDelta * Cos(2 * tTheta)) * tV2;
            if (tArg <= 0) return Infinity();
            tSum += Sin(tTheta) / Sqrt(tArg);
        }
        return tSum * Pi() / kN;
    }

    // int_0^aX x^2 AngularIntegral(x) dx: the multiplicity is (1 - eps) sqrt(1 + eps) n_0 2 pi Integral(H R) / H^3
    double Integral(double aX, double aDelta)
    {
        const int kN = 1000;
        double tSum = 0;
        for (int i = 0; i < kN; i++) {
            double tX = (i + 0.5) * aX / kN;
            tSum += tX * tX * AngularIntegral(tX, aDelta);
        }
        return tSum * aX / kN;
    }

    struct Source {
        double n0;         // rest-frame density [GeV^3]
        double eps;
        double Factor() const { return (1 - eps) * Sqrt(1 + eps) * n0 * 2 * Pi(); }
        // Multiplicity in a source of radius aR [GeV^-1]
        double N(double aR, double aH, double aDelta) const
        {
            if (aH == 0) return Factor() * 2 * aR * aR * aR / 3;
            return Factor() * Integral(aH * aR, aDelta) / (aH * aH * aH);
        }
        // Largest H [GeV] at which aNReq is reached below the speed of light: infinite for delta = 0
        double HC(double aDelta, double aNReq) const
        {
            if (aDelta == 0) return Infinity();
            return Power(Factor() * Integral(MaxX(aDelta), aDelta) / aNReq, 1. / 3);
        }
    };

    bool ParseRange(const char *aArg, double &aMin, double &aMax, double &aStep)
    {
        return sscanf(aArg, "%lf:%lf:%lf", &aMin, &aMax, &aStep) == 3 && aStep > 0 && aMax >= aMin;
    }

    void Usage()
    {
        printf("Usage: therm2_srlimit [SR.ini] [-share <dir>] [-H <min>:<max>:<step>] [-delta <min>:<max>:<step>]\n");
        exit(_ERROR_GENERAL_UNSUPORTED_VALUE_);
    }

}

int main(int argc, char **argv)
{
    TString tModelINI = "fomodel/SR.ini";
    TString tShareDir = "share/";
    double tHMin = 0.005, tHMax = 0.05, tHStep = 0.0025;
    double tDelMin = -0.9, tDelMax = 0.9, tDelStep = 0.1;
    bool tModelGiven = false;
    for (int i = 1; i < argc; i++) {
        TString tArg = argv[i];
        if (tArg == "-share" && i + 1 < argc) {
            tShareDir = argv[++i];
            if (!tShareDir.EndsWith("/")) tShareDir += "/";
        } else if (tArg == "-H" && i + 1 < argc) {
            if (!ParseRange(argv[++i], tHMin, tHMax, tHStep)) Usage();
        } else if (tArg == "-delta" && i + 1 < argc) {
            if (!ParseRange(argv[++i], tDelMin, tDelMax, tDelStep)) Usage();
        } else if (!tArg.BeginsWith("-") && !tModelGiven) {
            tModelINI = tArg;
            tModelGiven = true;
        } else {
            Usage();
        }
    }

    // Parameters of the model, read as in Model_SR::ReadParameters
    Configurator *tModelParam = new Configurator;
    Parser *tParser = new Parser(tModelINI.Data());
    tParser->ReadINI(tModelParam);
    delete tParser;
    Thermodynamics *tThermo = new Thermodynamics();
    double tH, tDel, tEps, tA, tNReq;
    try {
        if (tModelParam->GetParameter("Chemistry") != "chemical_potential") {
            printf("Only Chemistry = chemical_potential is supported\n");
            return _ERROR_CONFIG_PARAMETER_NOT_FOUND_;
        }
        tThermo->SetTemperature(tModelParam->GetParameter("Temperature").Atof() * 0.001);
        tThermo->SetChemistry(tModelParam->GetParameter("MuB").Atof() * 0.001,
                              tModelParam->GetParameter("MuI").Atof() * 0.001,
                              tModelParam->GetParameter("MuS").Atof() * 0.001,
                              tModelParam->GetParameter("MuC").Atof() * 0.001);
        tThermo->SetGammas(tModelParam->GetParameter("GammaQ").Atof(),
                           tModelParam->GetParameter("GammaS").Atof(),
                           tModelParam->GetParameter("GammaC").Atof());
        tH = tModelParam->GetParameter("H").Atof();
        tDel = tModelParam->GetParameter("del").Atof();
        tEps = tModelParam->GetParameter("eps").Atof();
        tA = tModelParam->GetParameter("A").Atof();
        tNReq = tModelParam->GetParameter("protons_req").Atof();
    } catch (TString &tError) {
        printf("Parameter %s not found in %s\n", tError.Data(), tModelINI.Data());
        return _ERROR_CONFIG_PARAMETER_NOT_FOUND_;
    }
    delete tModelParam;
    if (tA != 0) {
        printf("A = %g: only a freeze-out at a constant time (A = 0) is supported\n", tA);
        return _ERROR_GENERAL_UNSUPORTED_VALUE_;
    }
    if (!(Abs(tEps) < 1)) {
        printf("eps = %g: |eps| < 1 is needed\n", tEps);
        return _ERROR_GENERAL_UNSUPORTED_VALUE_;
    }
    if (!(tNReq > 0)) {
        printf("protons_req = %g: a positive multiplicity is needed\n", tNReq);
        return _ERROR_GENERAL_UNSUPORTED_VALUE_;
    }

    ParticleDB *tPartDB = new ParticleDB();
    tParser = new Parser((tShareDir + "particles.data").Data());
    tParser->ReadSHAREParticles(tPartDB);
    delete tParser;
    ParticleType *tProton = tPartDB->GetParticleType("pr0938plu");

    Source tSource = {RestFrameDensity(tProton, tThermo), tEps};
    printf("\n%s: T = %.1f MeV, mu(proton) = %.2f MeV, density of protons at rest %.5f fm^-3, eps = %g, "
           "protons_req = %g\n", tModelINI.Data(), tThermo->GetTemperature() * 1000,
           tThermo->GetChemicalPotential(tProton) * 1000, tSource.n0 / Power(kHbarC, 3), tEps, tNReq);

    // The point of the model file
    printf("\nH = %g GeV, delta = %g: ", tH, tDel);
    if (!(Abs(tDel) <= 1)) {
        printf("|delta| > 1, the transverse flow is not defined\n");
    } else {
        double tRMax = tH > 0 ? MaxX(tDel) / tH : Infinity();
        double tNMax = Finite(tRMax) ? tSource.N(tRMax, tH, tDel) : Infinity();
        if (Finite(tRMax))
            printf("flow slower than light up to R = %.3f fm, where N = %.2f\n", tRMax * kHbarC, tNMax);
        else
            printf("flow slower than light at any radius\n");
        if (tNMax < tNReq) {
            printf("  protons_req = %g needs a flow faster than light (H_c = %.4f GeV)\n", tNReq,
                   tSource.HC(tDel, tNReq));
        } else {
            double tLo = 0, tHi = Finite(tRMax) ? tRMax : 10 / kHbarC;
            while (tSource.N(tHi, tH, tDel) < tNReq) tHi *= 2;
            for (int i = 0; i < 50; i++) {
                double tMid = 0.5 * (tLo + tHi);
                (tSource.N(tMid, tH, tDel) < tNReq ? tLo : tHi) = tMid;
            }
            printf("  protons_req = %g at R = %.3f fm\n", tNReq, 0.5 * (tLo + tHi) * kHbarC);
        }
    }

    // Critical H for each delta, and the map of the grid
    int tNDel = static_cast<int>(Floor((tDelMax - tDelMin) / tDelStep + 1e-6)) + 1;
    int tNH = static_cast<int>(Floor((tHMax - tHMin) / tHStep + 1e-6)) + 1;
    printf("\nLargest H for which protons_req is reached with a flow slower than light, and the radius where the flow "
           "reaches c at that H\n");
    printf("  delta   H_c [GeV]   R_max(H_c) [fm]\n");
    std::vector<double> tHC(tNDel);
    for (int j = 0; j < tNDel; j++) {
        double tD = tDelMin + j * tDelStep;
        if (Abs(tD) < 1e-9) tD = 0;
        if (!(Abs(tD) <= 1)) {
            tHC[j] = QuietNaN();
            printf("  %5.2f   |delta| > 1, not defined\n", tD);
        } else {
            tHC[j] = tSource.HC(tD, tNReq);
            if (Finite(tHC[j]))
                printf("  %5.2f   %.4f      %.2f\n", tD, tHC[j], MaxX(tD) / tHC[j] * kHbarC);
            else
                printf("  %5.2f   none (flow slower than light at any radius)\n", tD);
        }
    }
    printf("\nMap: . allowed, X flow faster than light needed, ? |delta| > 1\n");
    printf("  delta \\ H [GeV] ");
    for (int i = 0; i < tNH; i += 2) printf("%-12.4f", tHMin + i * tHStep);
    printf("\n");
    for (int j = tNDel - 1; j >= 0; j--) {
        printf("  %5.2f           ", tDelMin + j * tDelStep);
        for (int i = 0; i < tNH; i++) {
            double tHi = tHMin + i * tHStep;
            printf("%-6s", IsNaN(tHC[j]) ? "?" : (tHi > tHC[j] ? "X" : "."));
        }
        printf("\n");
    }
    printf("\n");

    delete tPartDB;
    delete tThermo;
    return 0;
}
