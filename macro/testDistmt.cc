#include <iostream>
#include "TString.h"
#include "TSystem.h"
#include "TStyle.h"
#include "TLatex.h"
#include "/u/harabasz/HistogramTemplate/decorate_twopanels.C"

#include <vector>
#include <utility>

#include "StructParams.h"
#include "lustreRoot.h"

using namespace std;

#include "figure_distmt2.C"

// Saves a figure as PNG (aFileName, ending in .png) and as EPS next to it. The EPS on a page of the size of the canvas,
// 20 cm for 375 pixels (one column): ROOT scales the canvas to fit the page (20 x 26 cm by default) but not the widths
// of the lines, which in figures of several columns would otherwise come out several times thicker.
void saveFigure(TCanvas *aCanvas, const TString &aFileName) {
    aCanvas->SaveAs(aFileName);
    TString eps = aFileName;
    if (eps.EndsWith(".png")) eps.Remove(eps.Length() - 4);
    Float_t paperX, paperY;
    gStyle->GetPaperSize(paperX, paperY);
    gStyle->SetPaperSize(20. * aCanvas->GetWw() / 375, 20. * aCanvas->GetWh() / 375);
    aCanvas->SaveAs(eps + ".eps");
    gStyle->SetPaperSize(paperX, paperY);
}

using AllSubfigures = std::map<TString, std::pair<Subfigures, Subfigures>>; // H_E (e.g. H225_E4) -> pairof(Subfigures)

// Draws the upper and lower pad of a subfigure (from decorate_twopanels, divided at kPadSplit of the height) as
// subfigure ix of n in the current canvas, in ny rows of the same number of columns (the last row, if shorter,
// centred); each subfigure keeps its size in pixels (375 x 500 per column and row of the canvas)
static const double kPadSplit = 0.37375;
void drawColumn(TVirtualPad *pad_up, TVirtualPad *pad_down, int ix, int n, int ny = 1) {
    const int perRow = (n + ny - 1) / ny;
    const int iy = ix / perRow;
    const int inRow = TMath::Min(perRow, n - iy * perRow);
    const double x0 = (ix % perRow + 0.5 * (perRow - inRow)) / perRow;
    const double y0 = 1.0 * (ny - 1 - iy) / ny;
    pad_up->SetPad(x0, y0 + kPadSplit / ny, x0 + 1.0 / perRow, y0 + 1.0 / ny);
    pad_down->SetPad(x0, y0, x0 + 1.0 / perRow, y0 + kPadSplit / ny);
    pad_up->Draw();
    pad_down->Draw();
}

// Rows of a figure of n subfigures in columns: the five rapidity slices of the pi-/pi+ ratio of the m_T spectra with
// the ratio of the rapidity distributions in two (3 + 3), so that the panels can be larger in a paper
int figureRows(int n) { return n >= 5 ? 2 : 1; }

// Label (a), (b), ... of subfigure ix, in the top margin of its upper pad above the left edge of the frame, drawn in the
// canvas c (font precision 2: the size relative to the smaller of width and height, here of the pad)
void drawPanelLabel(TCanvas *c, TVirtualPad *pad_up, int ix) {
    const double padSize = TMath::Min(pad_up->GetWNDC() * c->GetWw(), pad_up->GetHNDC() * c->GetWh());
    const double canvasSize = TMath::Min(c->GetWw(), c->GetWh());
    const double x0 = pad_up->GetXlowNDC(), y0 = pad_up->GetYlowNDC(), w = pad_up->GetWNDC(), h = pad_up->GetHNDC();
    c->cd();
    TLatex *label = new TLatex(x0 + pad_up->GetLeftMargin() * w, y0 + (1 - 0.8 * pad_up->GetTopMargin()) * h,
                               Form("(%c)", 'a' + ix));
    label->SetNDC();
    label->SetTextFont(42);
    label->SetTextAlign(11);
    label->SetTextSize(0.05 * padSize / canvasSize);
    label->Draw();
}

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
                    drawColumn(canvases[2*ix], canvases[2*ix+1], ix, nx);
                }
                TString txtid = subfigureTxt(id); // particle, or m211over211 for the pi-/pi+ ratio
                TString strRap = rapRange[irap];
                if (id == kPionRatioRap) { // pi-/pi+ as a function of rapidity, one figure per H and epsilon
                    saveFigure(c, outName+"/pid"+txtid+"_y_"+HE+".png");
                    continue;
                }
                saveFigure(c, outName+"/pid"+txtid+strVar+strRap+"_"+HE+".png");
            }
        }
    }
}

// Rapidity slices of the m_T and p_T spectra (also used for Q^2) in the order of increasing y
static const int rapOrder[_N_RAP_] = {4, 3, 0, 1, 2};

// Figures of one parameter set, in its directory aOutDir (with hists2.root): p_T spectra of pi- and pi+ and the
// ratio pi-/pi+ of the m_T spectra with one column (upper and lower panel) per rapidity slice (those of the ratio with
// the ratio of the rapidity distributions as the sixth panel, in two rows, figureRows, labelled (a) to (f)), and the
// ratio pi-/pi+ of the rapidity distributions. The panels are the pads of figure_distmt2, also used in the figures of createPlots:
// their own parameter text (strParam) is taken out while these figures are saved and put back afterwards, and the
// parameters are written once, in the first column (the note on the scaling of the model to the data stays only there).
void createParamPlots(const std::pair<Subfigures, Subfigures> &subfigures, TString aOutDir, TString strParam,
                      TString set) {
    struct Figure {
        const std::map<int, std::vector<TVirtualPad *>> *slices;
        TString name;
    };
    vector<Figure> figures;
    const Int_t iPiM = indexOf(_N_IDS_, ids, -211);
    const Int_t iPiP = indexOf(_N_IDS_, ids, 211);
    for (Int_t id : {iPiM, iPiP}) {
        if (subfigures.second.count(id)) {
            figures.push_back({&subfigures.second.at(id), "pid" + subfigureTxt(id) + "_pt_rapslices"});
        }
    }
    if (subfigures.first.count(kPionRatio)) {
        figures.push_back({&subfigures.first.at(kPionRatio), "pid" + subfigureTxt(kPionRatio) + "_mt_rapslices"});
    }
    // the ratio of the rapidity distributions: alone and as the last panel of the figure of the m_T spectra
    const vector<TVirtualPad *> *ratioRap =
        subfigures.first.count(kPionRatioRap) ? &subfigures.first.at(kPionRatioRap).begin()->second : nullptr;
    if (subfigures.first.count(kPionRatioRap)) {
        figures.push_back({&subfigures.first.at(kPionRatioRap), "pid" + subfigureTxt(kPionRatioRap) + "_y"});
    }

    for (const Figure &figure : figures) {
        // Columns: the rapidity slices in the order of increasing y, or the only one of the rapidity ratio
        vector<const vector<TVirtualPad *> *> columns;
        for (int irap : rapOrder) {
            if (figure.slices->count(irap)) columns.push_back(&figure.slices->at(irap));
        }
        if (columns.empty() && figure.slices->size() == 1) columns.push_back(&figure.slices->begin()->second);
        const bool withRap = figure.name.EndsWith("_mt_rapslices"); // with the rapidity ratio and the labels (a), ...
        if (withRap && !columns.empty() && ratioRap != nullptr) columns.push_back(ratioRap);
        const int nx = columns.size();
        if (nx == 0) continue;
        const int ny = withRap ? figureRows(nx) : 1;
        const int perRow = (nx + ny - 1) / ny;

        TCanvas *c = new TCanvas(Form("param_%s_%s", figure.name.Data(), set.Data()), "", 0, 0, 375*perRow, 500*ny);
        vector<std::pair<TVirtualPad *, TObject *>> hidden;
        for (int ix = 0; ix < nx; ++ix) {
            TVirtualPad *pad_up = columns[ix]->at(1);
            TIter next(pad_up->GetListOfPrimitives());
            while (TObject *obj = next()) {
                TPaveText *pave = dynamic_cast<TPaveText *>(obj);
                if (pave == nullptr || pave->GetLine(0) == nullptr) continue;
                const TString text = pave->GetLine(0)->GetTitle();
                if (text == strParam || (ix > 0 && (text == kPionRatioNormText || text == kPtNormText))) {
                    // (the scaling to the data noted once, in column 0)
                    hidden.push_back(std::make_pair(pad_up, obj));
                }
            }
            drawColumn(pad_up, columns[ix]->at(2), ix, nx, ny);
            if (withRap) drawPanelLabel(c, pad_up, ix);
        }
        for (auto &[pad, obj] : hidden) pad->GetListOfPrimitives()->Remove(obj);

        // Parameters in the first column, where setOPT_text2 puts them in the upper panel (0.6-0.7 of the pad), with
        // the text size relative to the canvas instead of the pad (font precision 2: size relative to the smaller of
        // width and height)
        TVirtualPad *pad_up = columns[0]->at(1);
        double padSize = TMath::Min(pad_up->GetWNDC() * c->GetWw(), pad_up->GetHNDC() * c->GetWh());
        double canvasSize = TMath::Min(c->GetWw(), c->GetWh());
        double x0 = pad_up->GetXlowNDC(), y0 = pad_up->GetYlowNDC(), w = pad_up->GetWNDC(), h = pad_up->GetHNDC();
        c->cd();
        setOPT_text2(strParam, x0 + 0.6 * w, y0 + 0.6 * h, x0 + 0.7 * w, y0 + 0.7 * h, kBlack, 0.035 * padSize / canvasSize);

        saveFigure(c, aOutDir + "/" + figure.name + ".png");
        for (auto &[pad, obj] : hidden) pad->GetListOfPrimitives()->Add(obj);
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
    double temp; // freeze-out temperature in MeV, as in fomodel/SR_case<A,B>.ini
    TString name;
    TString outName;
    vector<StructParams> params;
    if (paramsCase == 'b' || paramsCase == 'B') {
        temp = 70.3;
        name = lustreUserDir() + "/HubbDeltCaseB_1000steps01_protons_req_110.9_histsHamiltonian_exptrapFireball_useExtrapSpec_interpolationLightCone_fixes_substeps_smoothed_Tf30_c/";
        outName = lustreUserDir() + "/HubbDeltCaseB_1000steps01_protons_req_110.9_histsHamiltonian_exptrapFireball_useExtrapSpec_interpolationLightCone_fixes_substeps_smoothed_Tf30_c/hists";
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
        temp = 49.63;
        name = lustreUserDir() + "/HubbDeltCaseA_1000steps01_protons_req_120.8_histsHamiltonian_exptrapFireball_useExtrapSpec_interpolationLightCone_fixes_substeps_smoothed_Tf30_c/";
        outName = lustreUserDir() + "/HubbDeltCaseA_1000steps01_protons_req_120.8_histsHamiltonian_exptrapFireball_useExtrapSpec_interpolationLightCone_fixes_substeps_smoothed_Tf30_c/hists";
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
        createParamPlots(subfigures, aOutName, paramText(temp, param), param.ToString());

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
