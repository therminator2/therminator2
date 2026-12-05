#include <iostream>
#include "TString.h"
#include "TSystem.h"
#include "/u/harabasz/HistogramTemplate/decorate_twopanels.C"

#include <vector>
#include <utility>

#include "StructParams.h"

using namespace std;

#include "figure_distmt2.C"

using AllSubfigures = std::map<TString, std::pair<Subfigures, Subfigures>>; // H_E (e.g. H225_E4) -> pairof(Subfigures)

template<std::size_t Index>
void createPlots(AllSubfigures allSubfigures, TString outName) {
    TString strVar = Index > 0 ? "_pt_" : "_mt_";
    for (auto &[HE, rest1] : allSubfigures) {
        for (auto &[id, rest2] : std::get<Index>(rest1)) {
            for (auto &[irap, canvases] : rest2) {
                cout << HE.Data() << ", " << id << ", " << irap << ", canvases size " << canvases.size() << endl;
                int nx = canvases.size()/2;
                TCanvas *c = new TCanvas(Form("main_%s_%s_%i_%i", strVar.Data(), HE.Data(), id, irap),"",0,0,375*nx,500);
                for (int ix = 0; ix < nx; ++ix) {
                    TVirtualPad *pad_up = canvases[2*ix];
                    TVirtualPad *pad_down = canvases[2*ix+1];
                    double ylow = pad_up->GetYlowNDC();
                    double yup  = ylow + pad_up->GetHNDC();
                    double xlow = 1.0 * ix / nx;
                    double xup = 1.0 * (ix+1) / nx;
                    pad_up->SetPad(xlow, ylow, xup, yup);
                    pad_up->Draw();
                    ylow = pad_down->GetYlowNDC();
                    yup  = ylow + pad_down->GetHNDC();
                    xlow = 1.0 * ix / nx;
                    xup = 1.0 * (ix+1) / nx;
                    pad_down->SetPad(xlow, ylow, xup, yup);
                    pad_down->Draw();
                }
                TString txtid = subfigureTxt(id); // particle, or m211over211 for the pi-/pi+ ratio
                TString strRap = rapRange[irap];
                if (id == kPionRatioRap) { // pi-/pi+ as a function of rapidity, one figure per H and epsilon
                    c->SaveAs(outName+"/pid"+txtid+"_y_"+HE+".png");
                    continue;
                }
                c->SaveAs(outName+"/pid"+txtid+strVar+strRap+"_"+HE+".png");
            }
        }
    }
}


// Input of figure_distmt2 for one parameter set: <name>/<set>/events.root if the jobs have been merged
// with mergeJobOutput.py, otherwise the pattern <name>/<set>_fileNUM/sr/ of the job directories
TString eventSource(const TString &name, const TString &set, int dirs, int files)
{
    TString merged = Form("%s/%s/events.root", name.Data(), set.Data());
    TString jobs = Form("%s/%s_fileNUM/sr/", name.Data(), set.Data());

    int jobsWithEvents = 0;
    for (int j = 1; j <= dirs; ++j) {
        TString dir = jobs;
        dir.ReplaceAll("NUM", TString::Itoa(j, 10));
        for (int i = 0; i < files; ++i) {
            if (!gSystem->AccessPathName(Form("%sevent%03i.root", dir.Data(), i))) {
                ++jobsWithEvents;
                break;
            }
        }
    }

    if (gSystem->AccessPathName(merged)) {
        cout << set << ": not merged, reading " << jobsWithEvents << " job directories" << endl;
        return jobs;
    }
    cout << set << ": merged, reading " << merged << endl;
    if (jobsWithEvents > 0) {
        cout << "WARNING: " << set << ": " << jobsWithEvents << " job directories with event files besides "
            << merged << " are ignored (merged with --keep, or finished after the merging)" << endl;
    }
    return merged;
}

void testDistmt(char paramsCase = 'b')
{
    static ParticleCoor Particle;
    Int_t   Events;

    const int dirs = 100;
    const int files = 1;
    const double temp = 49.6;
    TString name;
    TString outName;
    vector<StructParams> params;
    if (paramsCase == 'b' || paramsCase == 'B') {
        name = "/lustre/hades/user/harabasz/HubbDeltCaseB_1000steps01_protons_req_110.9_histsHamiltonian_exptrapFireball_useExtrapSpec_interpolationLightCone_fixes_substeps_smoothed_Tf30_c/";
        outName = "/lustre/hades/user/harabasz/HubbDeltCaseB_1000steps01_protons_req_110.9_histsHamiltonian_exptrapFireball_useExtrapSpec_interpolationLightCone_fixes_substeps_smoothed_Tf30_c/hists";
        params = {
            StructParams{ "H100", "E0", "D0", 0.0100, 0.0, 0.0},//
            StructParams{ "H100", "E0", "D2", 0.0100, 0.0, 0.2},//
            StructParams{ "H100", "E0", "D4", 0.0100, 0.0, 0.4},//
            StructParams{ "H150", "E0", "D0", 0.0150, 0.0, 0.0},//
            StructParams{ "H150", "E0", "D2", 0.0150, 0.0, 0.2},//
            StructParams{ "H150", "E0", "D4", 0.0150, 0.0, 0.4},
            StructParams{ "H225", "E0", "D0", 0.0225, 0.0, 0.0},//
            StructParams{ "H225", "E0", "D2", 0.0225, 0.0, 0.2},//
            StructParams{ "H225", "E0", "D4", 0.0225, 0.0, 0.4},
            StructParams{ "H300", "E0", "D0", 0.0300, 0.0, 0.0},//
            StructParams{ "H300", "E0", "D2", 0.0300, 0.0, 0.2},//
            StructParams{ "H300", "E0", "D4", 0.0300, 0.0, 0.4},
            StructParams{ "H150", "E0", "D6", 0.0150, 0.0, 0.6},
            StructParams{ "H225", "E0", "D6", 0.0225, 0.0, 0.6},
            StructParams{ "H300", "E0", "D6", 0.0300, 0.0, 0.6},
            StructParams{ "H150", "E0", "D8", 0.0150, 0.0, 0.8},
            StructParams{ "H225", "E0", "D8", 0.0225, 0.0, 0.8},
            StructParams{ "H300", "E0", "D8", 0.0300, 0.0, 0.8},
            // ---
            StructParams{ "H150", "E4", "D4", 0.0150, -0.4, 0.4},
            StructParams{ "H225", "E4", "D4", 0.0225, -0.4, 0.4},
            StructParams{ "H300", "E4", "D4", 0.0300, -0.4, 0.4},
            StructParams{ "H150", "E4", "D6", 0.0150, -0.4, 0.6},
            StructParams{ "H225", "E4", "D6", 0.0225, -0.4, 0.6},
            StructParams{ "H300", "E4", "D6", 0.0300, -0.4, 0.6},
            StructParams{ "H150", "E4", "D8", 0.0150, -0.4, 0.8},
            StructParams{ "H225", "E4", "D8", 0.0225, -0.4, 0.8},
            StructParams{ "H300", "E4", "D8", 0.0300, -0.4, 0.8},
            StructParams{ "H150", "E0", "D11", 0.0150, 0.0, 1.0},
            StructParams{ "H225", "E0", "D11", 0.0225, 0.0, 1.0},
            StructParams{ "H300", "E0", "D11", 0.0300, 0.0, 1.0},
            StructParams{ "H150", "E0", "D13", 0.0150, 0.0, 1.2},
            StructParams{ "H225", "E0", "D13", 0.0225, 0.0, 1.2},
            StructParams{ "H300", "E0", "D13", 0.0300, 0.0, 1.2},
            // ---
            StructParams{ "H225", "E2", "D4", 0.0225, -0.2, 0.4},
            StructParams{ "H225", "E6", "D4", 0.0225, -0.6, 0.4},
            StructParams{ "H225", "E8", "D4", 0.0225, -0.8, 0.4},
        };

    } else {
        name = "/lustre/hades/user/harabasz/HubbDeltCaseA_1000steps01_protons_req_120.8_histsHamiltonian_exptrapFireball_useExtrapSpec_interpolationLightCone_fixes_substeps_smoothed_Tf30_c/";
        outName = "/lustre/hades/user/harabasz/HubbDeltCaseA_1000steps01_protons_req_120.8_histsHamiltonian_exptrapFireball_useExtrapSpec_interpolationLightCone_fixes_substeps_smoothed_Tf30_c/hists";
        params = {
            StructParams{ "H100", "E0", "D2", 0.0100, 0.0, 0.2},//
                StructParams{ "H150", "E0", "D2", 0.0150, 0.0, 0.2},//
                StructParams{ "H200", "E0", "D2", 0.0200, 0.0, 0.2},//
                StructParams{ "H100", "E0", "D4", 0.0100, 0.0, 0.4},//
                StructParams{ "H150", "E0", "D4", 0.0150, 0.0, 0.4},//
                StructParams{ "H200", "E0", "D4", 0.0200, 0.0, 0.4},//
                StructParams{ "H100", "E0", "D6", 0.0100, 0.0, 0.6},//
                StructParams{ "H150", "E0", "D6", 0.0150, 0.0, 0.6},//
                StructParams{ "H200", "E0", "D6", 0.0200, 0.0, 0.6},//
        };
    }
    Int_t aEventDirs = dirs;
    Int_t aEventFiles = files;

    AllSubfigures allSubfigures;

    for (auto param : params) {
        double Hubb = param.hubble;
        double epsi = param.epsilon;
        double delt = param.delta;

        cout << endl << "H = " << Hubb << "\t eps = " << epsi <<  "\t delta = " << delt << endl;

        TString aEventDir = eventSource(name, param.ToString(), aEventDirs, aEventFiles);
        TString aOutName  = Form("%s/%s",outName.Data(),param.ToString().Data());
        std::pair<Subfigures, Subfigures> subfigures = figure_distmt2(aEventDir,aEventDirs,aOutName,temp,param,aEventFiles);

        TString HE = param.strHubble + "_" + param.strEpsilon; // one figure per H and epsilon, one panel per delta
        for (auto& [id, rest1] : subfigures.first) {
            for (auto &[irap, canvases] : rest1) {
                allSubfigures[HE].first[id][irap].push_back(canvases[1]);
                allSubfigures[HE].first[id][irap].push_back(canvases[2]);
            }
        }
        for (auto& [id, rest1] : subfigures.second) {
            for (auto &[irap, canvases] : rest1) {
                allSubfigures[HE].second[id][irap].push_back(canvases[1]);
                allSubfigures[HE].second[id][irap].push_back(canvases[2]);
            }
        }
    }
    createPlots<0>(allSubfigures, outName);
    createPlots<1>(allSubfigures, outName);
}
