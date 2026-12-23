/********************************************************************************
 *                                                                              *
 *             THERMINATOR 2: THERMal heavy-IoN generATOR 2                     *
 *                                                                              *
 * Version:                                                                     *
 *      Release, 2.0.3, 1 February 2011                                         *
 *                                                                              *
 * Authors:                                                                     *
 *      Mikolaj Chojnacki   (Mikolaj.Chojnacki@ifj.E()du.pl)                      *
 *      Adam Kisiel         (kisiel@if.pw.E()du.pl)                               *
 *      Wojciech Broniowski (Wojciech.Broniowski@ifj.E()du.pl)                    *
 *      Wojciech Florkowski (Wojciech.Florkowski@ifj.E()du.pl)                    *
 *                                                                              *
 * Project homepage:                                                            *
 *      http://therminator2.ifj.E()du.pl/                                         *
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
#include "/u/harabasz/HistogramTemplate/drawStyle.C"
#include "/u/harabasz/utils/root_utils.h"
#include <iostream>
#include <TRegexp.h>
#include <TFile.h>
#include <TH2D.h>
#include <TH1D.h>
#include <TLine.h>
#include <TCanvas.h>
#include <TVirtualPad.h>
#include <TPad.h>
#include <TMath.h>
#include <TStyle.h>
#include <TObjArray.h>
#include <TGraph.h>
#include <TGraphErrors.h>
#include <TGraphAsymmErrors.h>
#include <TArrow.h>
#include <TString.h>
#include <TObjString.h>
#include <TSystem.h>
#include "events2chain.C"
#include "model2legend.C"
#include "hist2xml.C"

#include "integrate_mt.h"   //include ukradziony Szymonowi

#define  _N_HISTOGRAMS_ 12
#define  _N_IDS_ 4
#define  _N_RAP_ 5

static const Int_t ids[_N_IDS_] = { -211, 211, 2212, 3122 };
static const TString partNames[] = { "#pi^{#minus}",  "#pi^{#plus}",  "p", "#Lambda" };
static const Int_t   XBins  = 40;
static const Float_t XMin   = 0.0;
static const Float_t XMax   = 1000;

// Rapidity ranges of the m_T and p_T spectra (y in the centre-of-mass frame)
static const TString graphName[_N_RAP_] = {"Graph_from_exp_1","Graph_from_exp_15_25","Graph_from_exp_35_45","Graph_from_exp_m25_m15","Graph_from_exp_m45_m35"};
static const TString rapRange[_N_RAP_] = {"m00","12","34","m21","m43"};
static const TString rapName[_N_RAP_] = {"-0.05 < y < 0.05","0.15 < y < 0.25","0.35 < y < 0.45","-0.25 < y < -0.15","-0.45 < y < -0.35"};

// Experimental p_T spectra of pi- and pi+ (HADES analysis files, read from the current directory): histograms
// Pt_Corr_pim_y<N>_mult3 (also in the pi+ file), centrality 0-10% (mult3), in bins of 0.1 in laboratory rapidity
// starting at 0.09, i.e. bin N is y_cm = y_lab - 0.74 in [0.1 N - 0.65, 0.1 N - 0.55]; not scaled
static const TString expFilePtName[2] = {"pim_Standard_20PrecMinEff_25MeVBins_test.root", "pip_Standard_20PrecMinEff_25MeVBin_news.root"};
static const Int_t expRapBinPt[_N_RAP_] = {6, 8, 10, 4, 2};
TString graphNamePt(int j) { return Form("Pt_Corr_pim_y%d_mult3", expRapBinPt[j]); }

static const int rapBins = 80;
static const double rapMin = -4;
static const double rapMax = 4;

static const Int_t   PtBins  = 40;
static const Float_t PtMin   = 0.0;
static const Float_t PtMax   = 1000;
// Upper limit of the p_T axis of the figures (the spectra are filled up to PtMax)
static const Float_t PtMaxDraw = 600;

// Range of the lower panels (data / model) of all figures, also of compareSetups.cc
static const Double_t kRatioMin = 0, kRatioMax = 2.2;

// Arrow at x for a ratio y outside the range of the lower panels, pointing out of it (up above kRatioMax, down below
// kRatioMin), in the colour of the markers, in the current pad; nothing for x outside [aXmin, aXmax], the x range of the panel
void drawRatioArrow(double x, double y, Int_t aColor, double aXmin, double aXmax)
{
    if ((y <= kRatioMax && y >= kRatioMin) || x < aXmin || x > aXmax || !TMath::Finite(y)) return;
    const bool up = y > kRatioMax;
    const double span = kRatioMax - kRatioMin;
    const double tip = up ? kRatioMax - 0.03 * span : kRatioMin + 0.03 * span;
    const double tail = up ? tip - 0.25 * span : tip + 0.25 * span;
    TArrow *arrow = new TArrow(x, tail, x, tip, 0.006, "|>");
    arrow->SetLineColor(aColor);
    arrow->SetFillColor(aColor);
    arrow->SetLineWidth(2);
    arrow->Draw();
}

void drawRatioArrows(const TGraph *aRatio, Int_t aColor, double aXmin, double aXmax)
{
    for (int i = 0; i < aRatio->GetN(); ++i) drawRatioArrow(aRatio->GetX()[i], aRatio->GetY()[i], aColor, aXmin, aXmax);
}

// Bins without a ratio are empty
void drawRatioArrows(const TH1 *aRatio, Int_t aColor, double aXmin, double aXmax)
{
    for (int i = 1; i <= aRatio->GetNbinsX(); ++i) {
        if (aRatio->GetBinContent(i) != 0) drawRatioArrow(aRatio->GetBinCenter(i), aRatio->GetBinContent(i), aColor, aXmin, aXmax);
    }
}

static const Int_t LINE_WIDTH = 3;

// Colours and markers of the curves (components of a spectrum, productions in compareSetups.cc): the colours of Okabe
// and Ito (told apart with the common kinds of colour blindness; without yellow, too light on white), and, to tell the
// curves apart also in black and white, open markers along the lines, all of them solid (dash patterns are lost on the
// smooth curves in the PNG figures, which consist of segments of 1-2 pixels): none for the first curve (the total,
// the first production), then circle, square, triangle up, triangle down, diamond and cross. The data: closed markers
// with error bars, not connected.
static const char *kCurveColorCodes[] = {"#000000", "#D55E00", "#0072B2", "#009E73", "#CC79A7", "#E69F00", "#56B4E9"};
static const Int_t kCurveMarkers[] = {0, 24, 25, 26, 32, 27, 28};
static const Int_t kNCurveColors = sizeof(kCurveColorCodes) / sizeof(kCurveColorCodes[0]);
static const Int_t kNCurveMarkers = sizeof(kCurveMarkers) / sizeof(kCurveMarkers[0]);
static const double kCurveMarkerSize = 1.5;
static const double kCurveMarkerSpacing = 25; // pixels between the markers along a curve (frame 255 pixels wide)

Int_t curveColor(int i) { return TColor::GetColor(kCurveColorCodes[i % kNCurveColors]); }

// Open marker with lines 2 pixels wide, 0 for none: ROOT encodes the width in the style number, found here with its
// decoding (TAttMarker::GetMarkerStyleBase, GetMarkerLineWidth)
Int_t curveMarker(int i)
{
    const Int_t base = kCurveMarkers[i % kNCurveMarkers];
    if (base == 0) return 0;
    for (Int_t style = 50; style < 200; ++style) {
        if (TAttMarker::GetMarkerStyleBase(style) == base && TAttMarker::GetMarkerLineWidth(style) == 2) return style;
    }
    return base;
}

// Line and marker attributes of curve i (the markers also for the legend, option "lp" with a marker)
void setCurveStyle(TH1 *h, int i)
{
    h->SetLineColor(curveColor(i));
    h->SetLineStyle(1);
    h->SetLineWidth(LINE_WIDTH);
    h->SetMarkerStyle(curveMarker(i));
    h->SetMarkerColor(curveColor(i));
    h->SetMarkerSize(kCurveMarkerSize);
}

// Markers of curve i along the histogram h drawn in the current pad, at every step-th bin centre (about
// kCurveMarkerSpacing pixels apart in a frame of 255 pixels from aXmin to aXmax), staggered between the aNMarked curves
// with markers (aRank: the place among them) so that they do not lie on each other; only bins inside the frame (aYmin,
// aYmax] and with a positive content
void drawCurveMarkers(TH1 *h, int i, int aRank, int aNMarked, double aXmin, double aXmax, double aYmin, double aYmax)
{
    if (curveMarker(i) <= 0 || aNMarked <= 0) return;
    const double pixelsPerBin = 0.68 * 375 * h->GetBinWidth(1) / (aXmax - aXmin);
    const int step = TMath::Max(1, TMath::Nint(kCurveMarkerSpacing / pixelsPerBin));
    const int offset = aRank * step / aNMarked;
    TGraph *markers = new TGraph();
    for (int b = h->FindBin(aXmin + 1e-9) + offset; b <= h->FindBin(aXmax - 1e-9); b += step) {
        const double y = h->GetBinContent(b);
        if (y > 0 && y > aYmin && y <= aYmax) markers->SetPoint(markers->GetN(), h->GetBinCenter(b), y);
    }
    markers->SetMarkerStyle(curveMarker(i));
    markers->SetMarkerColor(curveColor(i));
    markers->SetMarkerSize(kCurveMarkerSize);
    if (markers->GetN() > 0) markers->Draw("p same");
}

// Model h at x, interpolated linearly between its bin centres (as the curve is drawn), with its error (aValue,
// aError); false where x is outside the bin centres, one of the two bins is empty or the error exceeds 50%: a ratio to
// the model is then left out (with the statistics of the model, the ratio would only show its fluctuations)
bool interpolateModel(const TH1 *h, double x, double &aValue, double &aError)
{
    const TAxis *axis = h->GetXaxis();
    if (x < axis->GetBinCenter(1) || x >= axis->GetBinCenter(h->GetNbinsX())) return false;
    int b = axis->FindFixBin(x);
    if (x < axis->GetBinCenter(b)) --b;
    const double c0 = h->GetBinContent(b), c1 = h->GetBinContent(b + 1);
    if (!(c0 > 0) || !(c1 > 0)) return false;
    const double w1 = (x - axis->GetBinCenter(b)) / (axis->GetBinCenter(b + 1) - axis->GetBinCenter(b));
    aValue = (1 - w1) * c0 + w1 * c1;
    aError = TMath::Sqrt(TMath::Power((1 - w1) * h->GetBinError(b), 2) + TMath::Power(w1 * h->GetBinError(b + 1), 2));
    return aError <= 0.5 * aValue;
}

// Factor that scales the model aModel to the same integral as the data aExp in [aXmin, aXmax]: the ratio of the sums of
// the data and of the model interpolated at the data points (interpolateModel, as in the lower panels) over the bins of
// the data with centres in the range; 1 without data there
double expScaleFactor(const TH1 *aModel, const TH1 *aExp, double aXmin, double aXmax) {
    double sumExp = 0, sumModel = 0;
    for (int i = 1; aExp != nullptr && i <= aExp->GetNbinsX(); ++i) {
        const double x = aExp->GetBinCenter(i), y = aExp->GetBinContent(i);
        double m, em;
        if (x < aXmin || x > aXmax || !(y > 0) || !interpolateModel(aModel, x, m, em)) continue;
        sumExp += y;
        sumModel += m;
    }
    return sumExp > 0 && sumModel > 0 ? sumExp / sumModel : 1;
}

// Range of m_T - m_0 (MeV/c^2) in which the model ratios pi-/pi+ of the m_T spectra are scaled to the data, so that the
// figures compare their shapes
static const double kPionRatioNormMin = 400, kPionRatioNormMax = 600;
static const TString kPionRatioNormText = "#splitline{model scaled to HADES}{at 400#minus600 MeV/#it{c}^{2}}";
// The model p_T spectra compared with the data are scaled to the data in the range of the figures, PtMin-PtMaxDraw:
// to the same maximum (kPtScaleToMax, the highest bin of the model to the highest point of the data), else to the same
// integral
static const bool kPtScaleToMax = true;
static const TString kPtNormText = kPtScaleToMax
    ? "#splitline{model scaled to the maximum}{of HADES}"
    : "#splitline{model scaled to the integral}{of HADES at #it{p}_{T} < 600 MeV/#it{c}}";

// Factor that scales the model p_T spectrum aModel to the data aExp (kPtScaleToMax); 1 without data
double ptScaleFactor(const TH1 *aModel, const TH1 *aExp) {
    if (!kPtScaleToMax) return expScaleFactor(aModel, aExp, PtMin, PtMaxDraw);
    double maxExp = 0, maxModel = 0;
    for (int i = 1; aExp != nullptr && i <= aExp->GetNbinsX(); ++i) {
        const double x = aExp->GetBinCenter(i);
        if (x >= PtMin && x <= PtMaxDraw) maxExp = TMath::Max(maxExp, aExp->GetBinContent(i));
    }
    for (int i = 1; i <= aModel->GetNbinsX(); ++i) {
        const double x = aModel->GetBinCenter(i);
        if (x >= PtMin && x <= PtMaxDraw) maxModel = TMath::Max(maxModel, aModel->GetBinContent(i));
    }
    return maxExp > 0 && maxModel > 0 ? maxExp / maxModel : 1;
}

// Scales the model ratio aModel to the data aExp at kPionRatioNormMin-Max; returns the factor
double scaleToExpRatio(TH1 *aModel, const TH1 *aExp) {
    const double factor = expScaleFactor(aModel, aExp, kPionRatioNormMin, kPionRatioNormMax);
    aModel->Scale(factor);
    return factor;
}

// Ratio data / model aRatio as a line in the colour of the model (curve 0, without markers; a single point as an x),
// with arrows for the points outside the range of the lower panels, in the current pad, from aXmin to aXmax, over a
// solid grey line at 1 (solid: not taken for a curve)
void drawModelRatio(TGraph *aRatio, double aXmin, double aXmax)
{
    TLine *one = new TLine(aXmin, 1, aXmax, 1);
    one->SetLineColor(kGray + 2);
    one->Draw();
    aRatio->SetLineColor(curveColor(0));
    aRatio->SetLineWidth(LINE_WIDTH);
    aRatio->SetMarkerStyle(5);
    aRatio->SetMarkerColor(curveColor(0));
    aRatio->SetMarkerSize(kCurveMarkerSize);
    if (aRatio->GetN() > 0) aRatio->Draw(aRatio->GetN() == 1 ? "p same" : "l same");
    drawRatioArrows(aRatio, curveColor(0), aXmin, aXmax);
}

// The same for a histogram of ratios (empty bins: no ratio)
void drawModelRatio(const TH1 *aRatio, double aXmin, double aXmax)
{
    TGraph *g = new TGraph();
    g->SetName(TString(aRatio->GetName()) + "_graph");
    for (int b = 1; b <= aRatio->GetNbinsX(); ++b) {
        const double x = aRatio->GetBinCenter(b), y = aRatio->GetBinContent(b);
        if (y != 0 && x >= aXmin && x <= aXmax) g->SetPoint(g->GetN(), x, y);
    }
    drawModelRatio(g, aXmin, aXmax);
}

int indexOf(int size, const int *arr, int elem)
{
    for (int i = 0; i < size; ++i)
        if (arr[i] == elem)
            return i;

    return -1;
}

int fatherIndex(int pdg, int fatherpid)
{
    if (pdg == 211)
    {
        if(fatherpid == 211)  return 1;
        else if(fatherpid == 1114   || fatherpid == 2114  ||fatherpid ==2214   || fatherpid == 2224) return 2;
        else if( fatherpid == 12112 || fatherpid == 12212 || fatherpid == 1214 || fatherpid == 2124)  return 3;
        else if(fatherpid == 113    || fatherpid == 213)  return 6;
        else if(fatherpid == 223)                         return 5;
        else if(fatherpid == 311)                         return 4;
        else if(fatherpid == 323)                         return 7;
        else if(fatherpid == 3122)                        return 8;
        else if(fatherpid == 3214)                        return 9;
        else if(fatherpid == 3222)                        return 10;
        else if(fatherpid == 3224)                        return 11;
        else return -1;
    }
    else if (pdg == -211)
    {
        if(fatherpid == -211) return 1;
        else if(fatherpid == 1114 || fatherpid == 2114 || fatherpid ==2214 || fatherpid == 2224) return 2;
        else if( fatherpid == 12112 || fatherpid == 12212 || fatherpid == 1214 || fatherpid == 2124) return 3;
        else if((fatherpid == 113) || (fatherpid == 213)) return 6;
        else if(fatherpid == 223)                         return 5;
        else if( fatherpid == 311)                        return 4;
        else if( fatherpid == 3122)                       return 7;
        else if( fatherpid == 3124)                       return 8;
        else if( fatherpid == 3112)                       return 9;
        else if( fatherpid == 3114 || fatherpid==3214)    return 10;
        else if( fatherpid == 3321 )                      return 11;
        else if( fatherpid == 3324 )                      return 12;
        else return -1;
    }
    else if (pdg == 2212)
    {
        if(fatherpid == 2212)
            return 1;
        else if((fatherpid == 3212) || (fatherpid == 3222))
            return 2;
        else if((fatherpid == 2114) || (fatherpid == 2214) || (fatherpid ==  2224))
            return 3;
        else if(fatherpid == 3122)
            return 4;
        else if( fatherpid == 12112 || fatherpid == 12212 || fatherpid == 1214 || fatherpid == 2124)
            return 5;
        else return -1;
    }
    else if (pdg == 321)
    {
        if(fatherpid == 321)  return 1;
        else if(fatherpid == 1114   || fatherpid == 2114  ||fatherpid ==2214   || fatherpid == 2224 || fatherpid == 31114  || fatherpid == 32114 ||fatherpid == 32214 || fatherpid == 32224) return 2;
        else if( fatherpid == 12112 || fatherpid == 12212 || fatherpid == 1214 || fatherpid == 2124)  return 3;
        else if(fatherpid == 113    || fatherpid == 213)  return 4;
        else if(fatherpid == 223)                         return 5;
        else return -1;
    }
    else if (pdg == 3122)
    {
        if(fatherpid == 3122) return 1;
        else if(fatherpid == 3212) return 2;
        else return -1;
    }
    else
        return -1;
}

int maxHist(int pdg)
{
    if (pdg == 211) return 5;
    else if (pdg == -211) return 5;
    else if (pdg == 2212) return 5;
    else if (pdg == 3122) return 3;
    else return 0;
}

TString titles(int pdg, int index)
{
    if (pdg == 211)
    {
        if (index == 0) return "#pi^{#plus} (total)";
        else if (index == 1) return "#pi^{#plus} primordial";
        else if (index == 2) return "#Delta(1232)";
        else if (index == 3) return "N(1440), N(1520)";
        else if (index == 4) return "K^{0}";
        else if (index == 5) return "#omega";
        else if (index == 6) return "#rho^{0} and #rho^{#plus}";
        else if (index == 7) return "K^{*}(892)";
        else if (index == 8) return "#Lambda(1405)";
        else if (index == 9) return "#Sigma";
        else if (index == 10) return "#Sigma^{#plus}";
        else if (index == 11) return "#Sigma(1385)";
    }
    else if (pdg == -211)
    {
        if (index == 0) return "#pi^{#minus} (total)";
        else if (index == 1) return "#pi^{#minus} primordial";
        else if (index == 2) return "#Delta(1232)";
        else if (index == 3) return "N(1440), N(1520)";
        else if (index == 4) return "K^{0}";
        else if (index == 5) return "#Lambda";
        else if (index == 6) return "#rho^{0} and #rho^{#plus}";
        else if (index == 7) return "#omega";
        else if (index == 8) return "#Lambda(1520)";
        else if (index == 9) return "#Sigma^{#minus}";
        else if (index == 10) return "#Sigma(1385)";
        else if (index == 11) return "#Xi";
        else if (index == 12) return "#Xi(1530)";
    }
    else if (pdg == 2212)
    {
        if (index == 0) return "p (total)";
        else if (index == 1) return "p primordial";
        else if (index == 2) return "#Sigma";
        else if (index == 3) return "#Delta";
        else if (index == 4) return "#Lambda^{0}";
        else if (index == 5) return "N*";
    }
    else if (3122)
    {
        if (index == 0) return "#Lambda (total)";
        else if (index == 1) return "#Lambda primordial";
        else if (index == 2) return "#Sigma^{0}";
    }
    return "";
}

TString idToTxt(int id) {
    TString txtid = TString::Itoa(abs(ids[id]),10);
    if (ids[id] < 0) { txtid.Prepend("m"); }
    return txtid;
}

int getRapBin(double y)
{
    if(y < 0.05 && y > -0.05)
        return 0;
    else if(y < 0.25 && y > 0.15)
        return 1;
    else if(y < 0.45 && y > 0.35)
        return 2;
    else if(y < -0.15 && y > -0.25)
        return 3;
    else if(y < -0.35 && y > -0.45)
        return 4;
    else
        return -1;
}

// Experimental spectrum as TH1D (the HADES analysis files have TH1F), nullptr if not found
TH1D *readExpSpectrum(TFile *file, TString name)
{
    TH1 *h = (file != nullptr && !file->IsZombie()) ? (TH1*) file->Get(name) : nullptr;
    if (h == nullptr) {
        cout << "WARNING: no histogram " << name << (file != nullptr ? TString(" in ") + file->GetName() : TString()) << endl;
        return nullptr;
    }
    TH1D *hD = new TH1D(Form("%s_%s", h->GetName(), TString(gSystem->BaseName(file->GetName())).ReplaceAll(".root", "").Data()),
            h->GetTitle(), h->GetNbinsX(), h->GetXaxis()->GetXmin(), h->GetXaxis()->GetXmax());
    for (int i = 0; i <= h->GetNbinsX() + 1; ++i) {
        hD->SetBinContent(i, h->GetBinContent(i));
        hD->SetBinError(i, h->GetBinError(i));
    }
    return hD;
}


struct ToReturn {
    TH1D *hExp;
    TLegend *legendPart;
    std::vector<TVirtualPad *> canvases;
};

// The experimental spectrum is hExpIn if given, otherwise graphName from expFile
ToReturn make_figure(Int_t id, Int_t j, TH1D *H1D[_N_IDS_][_N_HISTOGRAMS_][_N_RAP_], TH2F *hRatioPrimer, TString xtitle, TString ytitle, TString rapRange, TString rapName, TString subdir, TFile *expFile, TString graphName, TString strParam, TString aOutDir, TH1D *hExpIn = nullptr) {
    bool isPt = TString(H1D[0][0][0]->GetName()).Contains("_pt");

    TString txtid = idToTxt(id);

    // p_T spectra compared with the data: the total and its components scaled to the data (ptScaleFactor; the
    // caller has written them unscaled)
    if (isPt && hExpIn != nullptr) {
        const double factor = ptScaleFactor(H1D[id][0][j], hExpIn);
        for (int i = 0; i <= maxHist(ids[id]); ++i) H1D[id][i][j]->Scale(factor);
        cout << "p_T of " << txtid << ", " << subdir << ", " << rapName << ": model scaled by " << factor << endl;
    }
    if (isPt) { // x range of both panels (decorate_twopanels transfers it to the primer, which has the same binning)
        H1D[id][0][j]->GetXaxis()->SetRangeUser(PtMin, PtMaxDraw);
        hRatioPrimer->GetXaxis()->SetRangeUser(PtMin, PtMaxDraw);
    }
    vector<TVirtualPad *> canvases = decorate_twopanels(H1D[id][0][j], hRatioPrimer, "hist c", xtitle, ytitle, "Exp / Model ratio", false, 1, 0, 1001, H1D[id][0][j]->GetMaximum(), H1D[id][0][j]->GetMinimum(), 0.1);
    H1D[id][0][j]->SetTitle(titles(ids[id],0)); // has been erased in the decorate_twopanels function
    setCurveStyle(H1D[id][0][j], 0);
    if (isPt) {
        // The labels of the linear axis are up to 5 characters wide (0.025): with the offset 1.2 of decorate_twopanels
        // the subscript of the y axis title runs into them (1.45 is still not enough for pi+)
        H1D[id][0][j]->GetYaxis()->SetTitleOffset(1.6);
        // The pad has no bottom margin: the label 0, centred on the lower edge, would be cut in half by the lower panel.
        // Aligned to the bottom (31) it stands above the edge.
        H1D[id][0][j]->GetYaxis()->ChangeLabelByValue(0., -1, -1, 31);
        if (id == 0) {
            H1D[id][0][j]->SetMaximum(0.07);
        } else {
            H1D[id][0][j]->SetMaximum(0.025);
        }
       // H1D[id][0][j]->SetMaximum(1e-1);
       // H1D[id][0][j]->SetMaximum(1);
        H1D[id][0][j]->SetMinimum(2e-7);
    } else {
        if(id == 3)
        {
            H1D[id][0][j]->SetMaximum(1e-9);
            H1D[id][0][j]->SetMinimum(2e-13);
        }
        else
        {
            H1D[id][0][j]->SetMaximum(1e-4);
            H1D[id][0][j]->SetMinimum(2e-13);
        }
        canvases[1]->SetLogy();
    }
    canvases[0]->SetName(Form("canvas_%s_%s_%s",txtid.Data(),rapRange.Data(),subdir.Data()));
    canvases[1]->SetName(Form("canvas_%s_%s_%s_pad_up",txtid.Data(),rapRange.Data(),subdir.Data()));
    canvases[2]->SetName(Form("canvas_%s_%s_%s_pad_down",txtid.Data(),rapRange.Data(),subdir.Data()));
    hRatioPrimer->GetYaxis()->SetNdivisions(505);
    canvases[1]->cd();
    // Histogram legend
    TLegend* LegendPart    = new TLegend(0.65,0.68,0.9,0.9, "",    "brNDC");
    LegendPart->SetBorderSize(0);
    LegendPart->SetFillColor(0);
    LegendPart->SetFillStyle(1001);
    LegendPart->SetTextSize(0.025);
    LegendPart->SetName("LegendPart");
    // the markers smaller than on the curves: the entries of this legend are close together
    for(Int_t i=0; i<=maxHist(ids[id]); i++) {
        TGraph *entry = new TGraph();
        H1D[id][i][j]->TAttLine::Copy(*entry);
        H1D[id][i][j]->TAttMarker::Copy(*entry);
        entry->SetMarkerSize(1.0);
        LegendPart->AddEntry(entry, H1D[id][i][j]->GetTitle(), curveMarker(i) > 0 ? "lp" : "l");
    }

    // Histograms, the components with their markers (x range of the frame: that of the total, from decorate_twopanels;
    // y range: from its minimum, the lower edge with the logarithmic scale, to its maximum)
    TAxis *xTotal = H1D[id][0][j]->GetXaxis();
    const double xFrameMin = xTotal->GetBinLowEdge(xTotal->GetFirst()), xFrameMax = xTotal->GetBinUpEdge(xTotal->GetLast());
    const double yFrameMin = canvases[1]->GetLogy() ? H1D[id][0][j]->GetMinimum() : 0;
    for (int i = 1; i <= maxHist(ids[id]); ++i) {
        H1D[id][i][j]->Draw("c hist SAME");
        drawCurveMarkers(H1D[id][i][j], i, i - 1, maxHist(ids[id]), xFrameMin, xFrameMax, yFrameMin,
                         H1D[id][0][j]->GetMaximum());
    }

    TH1D *hExp = hExpIn;

    if (hExp == nullptr && expFile != nullptr) {
        hExp = (TH1D*) expFile->Get(graphName);
    }
    if (hExp != nullptr) {
        hExp->SetMarkerStyle(8);
        hExp->Draw("p same");
    }
    LegendPart ->Draw();
    TPaveText *partLabel = setOPT_text2(partNames[id].Data(),0.8,0.4761821,0.9,0.656007,kBlack,0.1);
    TPaveText *pt = setOPT_text2(rapName.Data(),0.25,0.85,0.45,0.95,9,0.039);
    if (isPt && hExp != nullptr) setOPT_text2(kPtNormText, 0.25, 0.73, 0.45, 0.83, kBlack, 0.035)->SetTextAlign(13);

    if(id < 3 && hExp != nullptr)
    {
        //pad2->cd();
        canvases[1]->cd();

        TPaveText *paraText = setOPT_text2(strParam,0.6,0.6,0.7,0.7,kBlack,0.035);

        int getNBins = hExp->GetNbinsX();
        TString strPt = "" ;
        if (isPt) {
           strPt = "_pt";
        }
        TH1D *hRatio = new TH1D(Form("hRatio%s_%s_%s_%s",strPt.Data(),subdir.Data(),txtid.Data(),rapRange.Data())," ;m_{T} - m_{0} [MeV/c^{2}];Exp / Model ratio",
                getNBins,hExp->GetXaxis()->GetXmin(),hExp->GetXaxis()->GetXmax());

        hRatio->GetXaxis()->SetTitleSize(0.06);
        hRatio->GetYaxis()->SetTitleSize(0.06);
        hRatio->GetXaxis()->SetTitleFont(42);
        hRatio->GetYaxis()->SetTitleFont(42);
        hRatio->GetYaxis()->SetTitleOffset(0.6);
        hRatio->GetXaxis()->SetTitleOffset(0.9);
        hRatio->GetYaxis()->CenterTitle();

        hRatio->GetXaxis()->SetLabelFont(42);
        hRatio->GetYaxis()->SetLabelFont(42);
        hRatio->GetXaxis()->SetLabelSize(0.06);
        hRatio->GetYaxis()->SetLabelSize(0.06);

        for(int i = 1; i <= getNBins; i++)
        {
            double yExp = hExp->GetBinContent(i);
            double xExp = hExp->GetBinCenter(i);
            double yModel, eModel;
            if (yExp > 0 && interpolateModel(H1D[id][0][j], xExp, yModel, eModel))
                hRatio->SetBinContent(i, yExp/yModel);
        }

        if(id == 2)
            hRatio->GetXaxis()->SetRangeUser(XMin,XMax);

        canvases[2]->cd();
        drawModelRatio(hRatio, xFrameMin, xFrameMax); // x range of the lower panel: that of the upper one
    }

    if (isPt) {
        cout << "KUKUKUK" << endl;
       // canvases[0]->SaveAs(aOutDir+"/pid"+txtid+"_"+rapRange+"_pt.png");
       // canvases[0]->SaveAs(aOutDir+"/pid"+txtid+"_"+rapRange+"_pt.C");
    } else {
       // canvases[0]->SaveAs(aOutDir+"/pid"+txtid+"_"+rapRange+"_mt.png");
       // canvases[0]->SaveAs(aOutDir+"/pid"+txtid+"_"+rapRange+"_mt.C");
    }
    return ToReturn{ hExp, LegendPart, canvases };
}

// Index of the pi-/pi+ ratio in Subfigures, after the particles 0 ... _N_IDS_-1
static const Int_t kPionRatio = _N_IDS_;
static const TString pionRatioName = "#pi^{#minus}/#pi^{#plus}";
// Upper limit of the m_T - m_0 axis of the ratio figures (the spectra go up to XMax)
static const Float_t XMaxRatio = 600;

// Particle (or ratio) in the names of the figures
TString subfigureTxt(int id) {
    return id >= kPionRatio ? TString("m211over211") : idToTxt(id); // kPionRatio and kPionRatioRap
}

// Ratio pi-/pi+ of the experimental m_T spectra graphName, in the bins where both spectra are measured, named name;
// nullptr if one of them is missing
TH1D *expPionRatio(TFile *expFilePiM, TFile *expFilePiP, TString graphName, TString name) {
    TH1D *hExpPiM = expFilePiM != nullptr ? (TH1D*) expFilePiM->Get(graphName) : nullptr;
    TH1D *hExpPiP = expFilePiP != nullptr ? (TH1D*) expFilePiP->Get(graphName) : nullptr;
    if (hExpPiM == nullptr || hExpPiP == nullptr) {
        return nullptr;
    }
    TH1D *hExp = (TH1D*) hExpPiM->Clone(name);
    hExp->Reset();
    for (int i = 1; i <= hExp->GetNbinsX(); ++i) {
        double yPiM = hExpPiM->GetBinContent(i);
        double yPiP = hExpPiP->GetBinContent(i);
        if (yPiM > 0 && yPiP > 0) {
            double ratio = yPiM / yPiP;
            double error = ratio * TMath::Sqrt(TMath::Power(hExpPiM->GetBinError(i) / yPiM, 2) +
                                               TMath::Power(hExpPiP->GetBinError(i) / yPiP, 2));
            hExp->SetBinContent(i, ratio);
            hExp->SetBinError(i, error);
        }
    }
    return hExp;
}

// Largest value + error of the filled bins (points), 0 for nullptr
double maxWithError(TH1 *h) {
    double result = 0;
    for (int i = 1; h != nullptr && i <= h->GetNbinsX(); ++i) {
        if (h->GetBinContent(i) > 0) result = TMath::Max(result, h->GetBinContent(i) + h->GetBinError(i));
    }
    return result;
}
double maxWithError(TGraph *g) {
    double result = 0;
    for (int i = 0; g != nullptr && i < g->GetN(); ++i) {
        result = TMath::Max(result, g->GetY()[i] + g->GetErrorY(i));
    }
    return result;
}

// Figure of the ratio pi-/pi+ of the m_T spectra, in the same layout as the spectra of make_figure: upper panel the ratio
// in the model (total spectra) and in the experiment, lower panel the double ratio Exp / Model; the model ratio is
// returned in hModel
ToReturn make_ratio_figure(Int_t j, TH1D *H1D[_N_IDS_][_N_HISTOGRAMS_][_N_RAP_], TH2F *hRatioPrimer, TString xtitle,
        TString rapRange, TString rapName, TString subdir, TFile *expFilePiM, TFile *expFilePiP, TString graphName,
        TString strParam, TH1D *&hModel) {
    const TString txtid = subfigureTxt(kPionRatio);
    const Int_t iPiM = indexOf(_N_IDS_, ids, -211);
    const Int_t iPiP = indexOf(_N_IDS_, ids, 211);

    // Model: total pi- over total pi+ (the weights 1/m_T^2 and the normalisations cancel)
    hModel = (TH1D*) H1D[iPiM][0][j]->Clone(Form("H0_%s_pid%s_%s", subdir.Data(), txtid.Data(), rapRange.Data()));
    hModel->Divide(H1D[iPiP][0][j]);
    // The clone keeps the range of the pi- spectrum set in make_figure, so GetMaximum() would return that
    hModel->SetMaximum();
    hModel->SetMinimum();

    // Experiment: in the bins where both spectra are measured; the model scaled to it at kPionRatioNormMin-Max
    TH1D *hExp = expPionRatio(expFilePiM, expFilePiP, graphName, Form("%s_pid%s", graphName.Data(), txtid.Data()));
    const double factor = scaleToExpRatio(hModel, hExp);
    if (hExp != nullptr) cout << "pi-/pi+ of m_T, " << subdir << ", " << rapName << ": model scaled by " << factor << endl;
    double maxRatio = TMath::Max(hModel->GetMaximum(), maxWithError(hExp));

    // Own primer of the lower panel, with the narrower m_T range (hRatioPrimer is shared by all the figures)
    TH2F *hPrimer = (TH2F*) hRatioPrimer->Clone(Form("%s_%s_%s", hRatioPrimer->GetName(), txtid.Data(), rapRange.Data()));
    hPrimer->GetXaxis()->SetRangeUser(XMin, XMaxRatio);
    hModel->GetXaxis()->SetRangeUser(XMin, XMaxRatio);

    vector<TVirtualPad *> canvases = decorate_twopanels(hModel, hPrimer, "hist c", xtitle, pionRatioName, "Exp / Model ratio", false, 1, 0, 1001, hModel->GetMaximum(), hModel->GetMinimum(), 0.1);
    hModel->SetTitle(pionRatioName + " (total)"); // has been erased in the decorate_twopanels function
    setCurveStyle(hModel, 0);
    hModel->SetMaximum(1.3 * maxRatio);
    hModel->SetMinimum(0);
    hModel->GetYaxis()->ChangeLabelByValue(0., -1, -1, 31); // above the lower edge, not cut by the lower panel
    canvases[0]->SetName(Form("canvas_%s_%s_%s",txtid.Data(),rapRange.Data(),subdir.Data()));
    canvases[1]->SetName(Form("canvas_%s_%s_%s_pad_up",txtid.Data(),rapRange.Data(),subdir.Data()));
    canvases[2]->SetName(Form("canvas_%s_%s_%s_pad_down",txtid.Data(),rapRange.Data(),subdir.Data()));
    hPrimer->GetYaxis()->SetNdivisions(505);
    canvases[1]->cd();
    // Histogram legend: only one line, below the rapidity range, which is in the upper right corner (in the upper
    // left one, as in the spectra, it would collide with the data points and the curve)
    TLegend* LegendPart    = new TLegend(0.65,0.76,0.9,0.84, "",    "brNDC");
    LegendPart->SetBorderSize(0);
    LegendPart->SetFillColor(0);
    LegendPart->SetFillStyle(1001);
    LegendPart->SetTextSize(0.025);
    LegendPart->SetName("LegendPart");
    LegendPart->AddEntry(hModel, hModel->GetTitle(), "l");

    if (hExp != nullptr) {
        hExp->SetMarkerStyle(8);
        hExp->Draw("p same");
        setOPT_text2(kPionRatioNormText, 0.25, 0.85, 0.45, 0.95, kBlack, 0.035)->SetTextAlign(13);
    }
    LegendPart ->Draw();
    TPaveText *partLabel = setOPT_text2(pionRatioName.Data(),0.7,0.4761821,0.9,0.656007,kBlack,0.1);
    TPaveText *pt = setOPT_text2(rapName.Data(),0.5,0.85,0.9,0.95,9,0.039);
    pt->SetTextAlign(33); // aligned with the right edge of the frame

    if (hExp != nullptr)
    {
        canvases[1]->cd();

        TPaveText *paraText = setOPT_text2(strParam,0.6,0.6,0.7,0.7,kBlack,0.035);

        int getNBins = hExp->GetNbinsX();
        TH1D *hRatio = new TH1D(Form("hRatio_%s_%s_%s",subdir.Data(),txtid.Data(),rapRange.Data())," ;m_{T} - m_{0} [MeV/c^{2}];Exp / Model ratio",
                getNBins,hExp->GetXaxis()->GetXmin(),hExp->GetXaxis()->GetXmax());

        hRatio->GetXaxis()->SetTitleSize(0.06);
        hRatio->GetYaxis()->SetTitleSize(0.06);
        hRatio->GetXaxis()->SetTitleFont(42);
        hRatio->GetYaxis()->SetTitleFont(42);
        hRatio->GetYaxis()->SetTitleOffset(0.6);
        hRatio->GetXaxis()->SetTitleOffset(0.9);
        hRatio->GetYaxis()->CenterTitle();

        hRatio->GetXaxis()->SetLabelFont(42);
        hRatio->GetYaxis()->SetLabelFont(42);
        hRatio->GetXaxis()->SetLabelSize(0.06);
        hRatio->GetYaxis()->SetLabelSize(0.06);

        // Double ratio (pi-/pi+)_exp / (pi-/pi+)_model
        for(int i = 1; i <= getNBins; i++)
        {
            double yExp = hExp->GetBinContent(i);
            double xExp = hExp->GetBinCenter(i);
            double yModel, eModel;
            if (yExp > 0 && interpolateModel(hModel, xExp, yModel, eModel))
                hRatio->SetBinContent(i, yExp/yModel);
        }
        hRatio->GetXaxis()->SetRangeUser(XMin,XMaxRatio);

        canvases[2]->cd();
        drawModelRatio(hRatio, XMin, XMaxRatio);
    }

    return ToReturn{ hExp, LegendPart, canvases };
}

// Index of the pi-/pi+ ratio of the rapidity distributions in Subfigures (one figure, irap = 0)
static const Int_t kPionRatioRap = _N_IDS_ + 1;
// Rapidity distributions of pi- and pi+ (HADES, Au+Au 1.23A GeV, EPJA 56 (2020) 259, Fig. 6, from HEPData, read from
// the current directory like the other experimental files); the model is compared with the 0-10% centrality class
static const TString expFileRapName = "HEPData-ins1796710-v1-root.root";
static const TString expDirRapPiM = "Figure 6a (negative pions)";
static const TString expDirRapPiP = "Figure 6b (positive pions)";
static const TString expGraphRap = "Graph1D_y1"; // 0-10%
static const TString expCentralityRap = "0#minus10%";
static const Double_t YMinRatio = -0.8;
static const Double_t YMaxRatio = 0.9;

// Ratio pi-/pi+ of the experimental rapidity distributions (the graphs have the points at the centres of the
// rapidity bins, without x errors), named name; nullptr if the file or one of the graphs is missing
TGraphErrors *expPionRatioRap(TFile *expFileRap, TString name) {
    if (expFileRap == nullptr || expFileRap->IsZombie()) {
        return nullptr;
    }
    TGraphAsymmErrors *gExpPiM = (TGraphAsymmErrors*) expFileRap->Get(expDirRapPiM + "/" + expGraphRap);
    TGraphAsymmErrors *gExpPiP = (TGraphAsymmErrors*) expFileRap->Get(expDirRapPiP + "/" + expGraphRap);
    for (auto [graph, dir] : {std::make_pair(gExpPiM, expDirRapPiM), std::make_pair(gExpPiP, expDirRapPiP)}) {
        if (graph == nullptr) {
            cout << "WARNING: no graph \"" << dir << "/" << expGraphRap << "\" in " << expFileRap->GetName()
                 << ", rapidity ratio without experimental data" << endl;
        }
    }
    if (gExpPiM == nullptr || gExpPiP == nullptr) {
        return nullptr;
    }
    TGraphErrors *gExp = new TGraphErrors();
    gExp->SetName(name);
    for (int i = 0; i < gExpPiM->GetN(); ++i) {
        double y = gExpPiM->GetX()[i];
        double yPiM = gExpPiM->GetY()[i];
        double yPiP = gExpPiP->Eval(y);
        if (TMath::Abs(gExpPiP->GetX()[i] - y) < 1e-6) {
            yPiP = gExpPiP->GetY()[i];
        }
        if (yPiM > 0 && yPiP > 0) {
            double ratio = yPiM / yPiP;
            double error = ratio * TMath::Sqrt(TMath::Power(gExpPiM->GetErrorY(i) / yPiM, 2) +
                                               TMath::Power(gExpPiP->GetErrorY(i) / yPiP, 2));
            int n = gExp->GetN();
            gExp->SetPoint(n, y, ratio);
            gExp->SetPointError(n, 0, error);
        }
    }
    cout << "pi-/pi+ vs rapidity: " << gExp->GetN() << " experimental points from " << expFileRap->GetName() << endl;
    return gExp;
}

// Figure of the ratio pi-/pi+ of the rapidity distributions, in the same layout as make_ratio_figure; the model ratio
// is returned in hModel, the experimental one in gExp (nullptr if the experimental file is not found)
vector<TVirtualPad *> make_ratio_rap_figure(TH1D *H1D_rap[_N_IDS_][_N_HISTOGRAMS_], TH2F *hRatioPrimer, TString subdir,
        TFile *expFileRap, TString strParam, TH1D *&hModel, TGraphErrors *&gExp) {
    const TString txtid = subfigureTxt(kPionRatio);
    const Int_t iPiM = indexOf(_N_IDS_, ids, -211);
    const Int_t iPiP = indexOf(_N_IDS_, ids, 211);
    const TString xtitle = "#it{y}_{cm}";

    // Model: total pi- over total pi+
    hModel = (TH1D*) H1D_rap[iPiM][0]->Clone(Form("H0_%s_rap_pid%s", subdir.Data(), txtid.Data()));
    hModel->Divide(H1D_rap[iPiP][0]);
    hModel->GetXaxis()->SetRangeUser(YMinRatio, YMaxRatio);

    // Experiment
    gExp = expPionRatioRap(expFileRap, Form("Graph_rap_from_exp_%s_pid%s", subdir.Data(), txtid.Data()));
    double maxRatio = 0;
    for (int i = hModel->FindBin(YMinRatio); i <= hModel->FindBin(YMaxRatio); ++i) {
        maxRatio = TMath::Max(maxRatio, hModel->GetBinContent(i));
    }
    maxRatio = TMath::Max(maxRatio, maxWithError(gExp));

    // Primer of the lower panel with the binning of the model histogram: decorate_twopanels takes the x range of the
    // primer from the histogram in bin numbers, with another binning the range would come out wrong
    TH2F *hPrimer = new TH2F(Form("%s_rap_%s", hRatioPrimer->GetName(), txtid.Data()), "",
            hModel->GetNbinsX(), hModel->GetXaxis()->GetXmin(), hModel->GetXaxis()->GetXmax(),
            hRatioPrimer->GetNbinsY(), hRatioPrimer->GetYaxis()->GetXmin(), hRatioPrimer->GetYaxis()->GetXmax());
    hPrimer->GetXaxis()->SetRangeUser(YMinRatio, YMaxRatio);
    vector<TVirtualPad *> canvases = decorate_twopanels(hModel, hPrimer, "hist c", xtitle, pionRatioName, "Exp / Model ratio", false, 1, 0, 1001, hModel->GetMaximum(), hModel->GetMinimum(), 0.1);
    hModel->SetTitle(pionRatioName + " (total)"); // has been erased in the decorate_twopanels function
    setCurveStyle(hModel, 0);
    hModel->SetMaximum(2.0 * maxRatio); // the ratio is flat in y: room above it for the labels
    hModel->SetMinimum(0);
    hModel->GetYaxis()->ChangeLabelByValue(0., -1, -1, 31); // above the lower edge, not cut by the lower panel
    canvases[0]->SetName(Form("canvas_%s_rap_%s",txtid.Data(),subdir.Data()));
    canvases[1]->SetName(Form("canvas_%s_rap_%s_pad_up",txtid.Data(),subdir.Data()));
    canvases[2]->SetName(Form("canvas_%s_rap_%s_pad_down",txtid.Data(),subdir.Data()));
    hPrimer->GetYaxis()->SetNdivisions(505);
    canvases[1]->cd();
    // Histogram legend: one line, below the centrality class, as in make_ratio_figure
    TLegend* LegendPart    = new TLegend(0.65,0.76,0.9,0.84, "",    "brNDC");
    LegendPart->SetBorderSize(0);
    LegendPart->SetFillColor(0);
    LegendPart->SetFillStyle(1001);
    LegendPart->SetTextSize(0.025);
    LegendPart->SetName("LegendPart");
    LegendPart->AddEntry(hModel, hModel->GetTitle(), "l");

    if (gExp != nullptr) {
        gExp->SetMarkerStyle(8);
        gExp->Draw("p same");
    }
    LegendPart ->Draw();
    TPaveText *partLabel = setOPT_text2(pionRatioName.Data(),0.7,0.4761821,0.9,0.656007,kBlack,0.1);
    TPaveText *pt = setOPT_text2(expCentralityRap.Data(),0.5,0.85,0.9,0.95,9,0.039);
    pt->SetTextAlign(33); // aligned with the right edge of the frame
    TPaveText *paraText = setOPT_text2(strParam,0.6,0.6,0.7,0.7,kBlack,0.035);

    if (gExp != nullptr)
    {
        // Double ratio (pi-/pi+)_exp / (pi-/pi+)_model at the experimental points
        TGraph *gRatio = new TGraph();
        gRatio->SetName(Form("gRatio_rap_%s_%s",subdir.Data(),txtid.Data()));
        for (int i = 0; i < gExp->GetN(); ++i) {
            double yModel, eModel;
            if (interpolateModel(hModel, gExp->GetX()[i], yModel, eModel))
                gRatio->SetPoint(gRatio->GetN(), gExp->GetX()[i], gExp->GetY()[i] / yModel);
        }

        canvases[2]->cd();
        drawModelRatio(gRatio, YMinRatio, YMaxRatio);
    }

    return canvases;
}

using Subfigures = std::map<int, std::map<int, std::vector<TVirtualPad *>>>; // id -> y -> canvases

// Text with the parameters of the model in the upper panels of the figures
TString paramText(double Temp, const StructParams &param)
{
    return Form("#splitline{%s %.1f, %s %.4f,}{%s %.1f, %s %.1f}","T = ",Temp,"H = ",param.hubble,"#delta = ",param.delta,
                "#varepsilon = ",param.epsilon);
}

std::pair<Subfigures, Subfigures> figure_distmt2(TString aEventDir, Int_t aEventDirs, TString aOutDir, double Temp, 
        StructParams param, Int_t aEventFiles = 10)
{
    gStyle->SetOptStat(0);
    gStyle->SetOptTitle(0);
    gROOT->ForceStyle();

    double Hubb = param.hubble;
    double epsi = param.epsilon;
    double delt = param.delta;

    cout << endl << "H = " << Hubb << "\t eps = " << epsi <<  "\t delta = " << delt << endl;

    std::pair<Subfigures, Subfigures> subfigures = std::make_pair(Subfigures(), Subfigures());

    TString outDir;
    TObjArray *tokens = aEventDir.Tokenize("/");
    int ntokens = tokens->GetEntries();
    TObjString *ostr = (TObjString*)tokens->At(ntokens-1);
    outDir = ostr->String();

    RootUtils::checkAndCreateDir(aOutDir.Data());

    // ##########################################################################
    // # READ ROOT FILES
    // ##########################################################################
    static ParticleCoor Particle;
    static StructParticle ParticleStruct;
    //Int_t   Events;
    Int_t   Events,Entries;
    TChain* Chain = events2chainBatch(aEventDir,aEventDirs, aEventFiles, &ParticleStruct, &Events);

    //TChain* Chain = events2chain(aEventDir, aEventFiles, &Particle, &Events);

    // ##########################################################################
    // HISTOGRAMS
    // ##########################################################################
    Float_t dX     = (XMax - XMin) / XBins;
    double rapdX = TMath::Abs(rapMax-rapMin)/rapBins;
    Float_t dPt     = (PtMax - PtMin) / PtBins;

    // temperatures compared to 0.1 MeV (case A: 49.63)
    auto isTemp = [Temp](double t) { return TMath::Abs(Temp - t) < 0.05; };
    double scaleFactor = 0;
    if(isTemp(49.6) || isTemp(70.3))
        scaleFactor = 1.61;
    else if(isTemp(63.7))
        scaleFactor = 1.057;
    else if(isTemp(63.5))
        scaleFactor = 1.;   //czynnik dla Motornenki z rozpadami lekkich jąder
    else {
        cout << "ERROR: figure_distmt2: no scale factor for the temperature " << Temp << " MeV" << endl;
        exit(1);
    }

    TH1D*   H1D[_N_IDS_][_N_HISTOGRAMS_][_N_RAP_];
    TH1D*   H1D_pt[_N_IDS_][_N_HISTOGRAMS_][_N_RAP_];
    TH1D*   H1D_rap[_N_IDS_][_N_HISTOGRAMS_];

    TString xtitle = "#it{m}_{T}#minus#it{m}_{0} [MeV/#it{c^{2}}]";
   // TString ytitle = "1/#it{m}_{t}^{2} #left.d^{2}#it{N}/d#it{m}_{t}d#it{y}#right|_{y=0} [(MeV/#it{c})^{-3}]";
    // No y = 0 in the titles: the spectra are in several rapidity ranges, given in the figures
    TString ytitle = "1/#it{m}_{T}^{2} d^{2}#it{N}/d#it{m}_{T}d#it{y} [(MeV/#it{c}^{2})^{-3}]";
    TString xtitle_pt = "#it{p}_{T} [MeV/#it{c}]";
   // TString ytitle_pt = "#left.d^{2}#it{N}/d#it{p}_{t}d#it{y}#right|_{y=0} [(MeV/#it{c})^{-1}]";
    TString ytitle_pt = "d^{2}#it{N}/d#it{p}_{T}d#it{y} [(MeV/#it{c})^{-1}]";

    // Create histograms
    for (int id = 0; id < _N_IDS_; ++id)
    {
        TString txtid = idToTxt(id);
        for(Int_t m=0;m<_N_HISTOGRAMS_;m++)
        {
            if (m == 0) {
                H1D_rap[id][0] = new TH1D(Form("H0_rap_pid%s",txtid.Data()), titles(ids[id],0), rapBins, rapMin, rapMax);
                H1D_rap[id][0]->Sumw2();
            } else {
                H1D_rap[id][m] = (TH1D*)  H1D_rap[id][0]->Clone(Form("H%i_rap_pid%s",m,txtid.Data()));
            }
            H1D_rap[id][m]->SetTitle(titles(ids[id],m));
            setTH1(H1D_rap[id][m],"#it{y}","d#it{N}/d#it{y}",m+1);
            H1D_rap[id][m]->GetXaxis()->SetNdivisions(507);
            setCurveStyle(H1D_rap[id][m], m);
            for(int i = 0; i < _N_RAP_;i++)
            {
                if (m == 0) {
                    H1D[id][0][i] = new TH1D(Form("H0_%s_pid%s_%s",param.ToString().Data(),txtid.Data(),rapRange[i].Data()), titles(ids[id],0), XBins, XMin, XMax);
                    H1D[id][0][i]->Sumw2();
                    H1D_pt[id][0][i] = new TH1D(Form("H0_pt_%s_pid%s_%s",param.ToString().Data(),txtid.Data(),rapRange[i].Data()), titles(ids[id],0), PtBins, PtMin, PtMax);
                    H1D_pt[id][0][i]->Sumw2();
                } else {
                    H1D[id][m][i] = (TH1D*)  H1D[id][0][i]->Clone(Form("H%i_%s_pid%s_%s",m,param.ToString().Data(),txtid.Data(),rapRange[i].Data()));
                    H1D_pt[id][m][i] = (TH1D*)  H1D_pt[id][0][i]->Clone(Form("H%i_pt_%s_pid%s_%s",m,param.ToString().Data(),txtid.Data(),rapRange[i].Data()));
                }
                H1D[id][m][i]->SetTitle(titles(ids[id],m));
                setTH1(H1D[id][m][i],xtitle,ytitle,m+1);
                H1D[id][m][i]->GetXaxis()->SetNdivisions(507);
                setCurveStyle(H1D[id][m][i], m);
                H1D_pt[id][m][i]->SetTitle(titles(ids[id],m));
                setTH1(H1D_pt[id][m][i],xtitle_pt,ytitle_pt,m+1);
                H1D_pt[id][m][i]->GetXaxis()->SetNdivisions(507);
                setCurveStyle(H1D_pt[id][m][i], m);
            }
        }
    }
    // Fill histograms
    Float_t Rap, Pt, Mt, M0;
    Int_t   fatherpid;
    Entries = Chain->GetEntries();
    cout << "Entries " << Entries << endl;
    for(Int_t i=0; i<Entries; i++)
    {
        Chain->GetEntry(i);
        Particle.FromStruct(ParticleStruct);
        int index = indexOf(_N_IDS_, ids, Particle.pid);
        if(index == -1)
            continue;
        if(Particle.E() == Particle.Pz())
            continue;
        Rap = 0.5 * TMath::Log((Particle.E()+Particle.Pz()) / (Particle.E()-Particle.Pz()));
        fatherpid = Particle.fatherpid;
        Pt  = TMath::Sqrt(Particle.Px()*Particle.Px() + Particle.Py()*Particle.Py())*1000.;
        Mt  = TMath::Sqrt(Particle.GetMass()*Particle.GetMass() + Particle.Px()*Particle.Px() + Particle.Py()*Particle.Py())*1000.;
        M0  = Particle.GetMass()*1000.;
        if (!TMath::Finite(Mt))
            continue;

        Float_t deno = 1./(Mt*Mt);
       // Float_t deno = 1;
        int rapElement = getRapBin(Rap);
        if(rapElement != -1) //rapidity range has to be equal to y bin width
        {
            H1D[index][0][rapElement]->Fill(Mt-M0, deno);
            H1D_pt[index][0][rapElement]->Fill(Pt);
            const int fdindx = fatherIndex(Particle.pid, fatherpid);

            if (fdindx > 0) {
                H1D[index][fdindx][rapElement]->Fill(Mt-M0, deno);
                H1D_pt[index][fdindx][rapElement]->Fill(Pt);
            }
        }
        H1D_rap[index][0]->Fill(Rap);
        const int fdindx = fatherIndex(Particle.pid, fatherpid);

        if (fdindx > 0) {
            H1D_rap[index][fdindx]->Fill(Rap);
        }
    }

    delete Chain;

    if (Entries <= 0) {
        return subfigures;
    }

    TFile *expFilePiM = new TFile("pionsNeg2.root");
    TFile *expFilePiP = new TFile("pionsPos2.root");
    TFile *expFileP   = new TFile("protons3.root");

    TFile *expFilePt[2] = {nullptr, nullptr}; // pi-, pi+
    for (int k = 0; k < 2; ++k) {
        if (gSystem->AccessPathName(expFilePtName[k])) {
            cout << "WARNING: " << expFilePtName[k] << " not found in " << gSystem->WorkingDirectory()
                 << ", p_T spectra without experimental data" << endl;
        } else {
            expFilePt[k] = TFile::Open(expFilePtName[k]);
        }
    }
    TH2F *hRatioPrimer = nullptr;
    TH2F *hRatioPrimerPt = nullptr;

    // Rescale histograms
    TFile *out = new TFile(aOutDir+"/hists2.root","RECREATE");
    for (int id = 0; id < _N_IDS_; ++id)
    {
        for(Int_t i=0; i<_N_HISTOGRAMS_; i++) {
            H1D_rap[id][i]->Scale(1.0 / (Events * rapdX));
            H1D_rap[id][i]->Write();
        }
        for(int j = 0; j < _N_RAP_; j++)
        {
            TString txtid = TString::Itoa(abs(ids[id]),10);
            if (ids[id] < 0)
                txtid.Prepend("m");

            for(Int_t i=0; i<_N_HISTOGRAMS_; i++) {
                if(id == 2) { //if it's a proton
                    H1D[id][i][j]->Scale(1.0 / (Events * rapdX * dX * scaleFactor));   //stary czynnik dla protonów to 1.61        nowy czynnik to (stara krotność/nowa krotność) 1.23
                    H1D_pt[id][i][j]->Scale(1.0 / (Events * rapdX * dPt * scaleFactor));   //stary czynnik dla protonów to 1.61        nowy czynnik to (stara krotność/nowa krotność) 1.23
                } else {
                    H1D[id][i][j]->Scale(1.0 / (Events * rapdX * dX ));
                    H1D_pt[id][i][j]->Scale(1.0 / (Events * rapdX * dPt ));
                }
            }
            // rapdX : szerokosc binu w Y
            // dX : szerokosc binu w mt

            // ##########################################################################
            // # PLOT HISTOGRAMS
            // ##########################################################################
            if (id == 0 && j == 0) {
                hRatioPrimer = new TH2F(Form("%s_ratioPrimer",H1D[id][0][j]->GetName()), "",
                        H1D[id][0][j]->GetNbinsX(),H1D[id][0][j]->GetXaxis()->GetXmin(),H1D[id][0][j]->GetXaxis()->GetXmax(),100,kRatioMin,kRatioMax);
                hRatioPrimerPt = new TH2F(Form("%s_ratioPrimerPt",H1D_pt[id][0][j]->GetName()), "",
                        H1D_pt[id][0][j]->GetNbinsX(),H1D_pt[id][0][j]->GetXaxis()->GetXmin(),H1D_pt[id][0][j]->GetXaxis()->GetXmax(),100,kRatioMin,kRatioMax);
            }
            TFile *expFile = nullptr;
            if(id == 0) //pi-
            {
                expFile  = expFilePiM;

            }
            else if(id == 1)    //pi+
            {
                expFile  = expFilePiP;
            }
            else if(id == 2)    //prot
            {
                expFile  = expFileP;
            }
            TString strParam = paramText(Temp, param);
            ToReturn result = make_figure(id, j, H1D, hRatioPrimer, xtitle, ytitle, rapRange[j], rapName[j], param.ToString(), expFile, graphName[j], 
                    strParam, aOutDir);
            out->cd();
            for (int i = 0; i <= maxHist(ids[id]); ++i) {
                //H1D[id][i][j]->Write(Form("H0_pid%s_%s",txtid.Data(),rapRange[j].Data()));
                H1D[id][i][j]->Write();
            }
            result.legendPart ->Write();

            if(id < 3 && result.hExp != nullptr) {
                result.hExp->Write(Form("%s_pid%s", result.hExp->GetName(), txtid.Data()));
            }
            subfigures.first[id][j] = result.canvases;            

            if (id < 2) { // p_T spectra of pions
                // written before make_figure, which scales them to the data
                out->cd();
                for (int i = 0; i <= maxHist(ids[id]); ++i) {
                   // H1D_pt[id][i][j]->Write(Form("H0_pt_pid%s_%s",txtid.Data(),rapRange[j].Data()));
                    H1D_pt[id][i][j]->Write();
                }
                TH1D *hExpPt = readExpSpectrum(expFilePt[id], graphNamePt(j));
                result = make_figure(id, j, H1D_pt, hRatioPrimerPt, xtitle_pt, ytitle_pt, rapRange[j], rapName[j], param.ToString(), nullptr, "",
                        strParam, aOutDir, hExpPt);
                out->cd();
                if (result.hExp != nullptr) {
                    result.hExp->Write(Form("Graph_pt_from_exp_%s_pid%s", rapRange[j].Data(), txtid.Data()));
                }
                subfigures.second[id][j] = result.canvases;
            }
        }
    }

    // Ratio pi-/pi+ of the m_T spectra, from the scaled spectra above
    for (int j = 0; j < _N_RAP_; j++)
    {
        TString strParam = paramText(Temp, param);
        TH1D *hModelRatio = nullptr;
        ToReturn result = make_ratio_figure(j, H1D, hRatioPrimer, xtitle, rapRange[j], rapName[j], param.ToString(),
                expFilePiM, expFilePiP, graphName[j], strParam, hModelRatio);
        out->cd();
        hModelRatio->Write();
        if (result.hExp != nullptr) {
            result.hExp->Write();
        }
        subfigures.first[kPionRatio][j] = result.canvases;
    }

    // Ratio pi-/pi+ of the rapidity distributions (only the ratio, no figures of the distributions themselves)
    {
        TString strParam = paramText(Temp, param);
        TFile *expFileRap = gSystem->AccessPathName(expFileRapName) ? nullptr : TFile::Open(expFileRapName);
        if (expFileRap == nullptr) {
            cout << "WARNING: " << expFileRapName << " not found in " << gSystem->WorkingDirectory()
                 << ", rapidity ratio without experimental data" << endl;
        }
        TH1D *hModelRatio = nullptr;
        TGraphErrors *gExpRatio = nullptr;
        vector<TVirtualPad *> canvases = make_ratio_rap_figure(H1D_rap, hRatioPrimer, param.ToString(), expFileRap,
                strParam, hModelRatio, gExpRatio);
        out->cd();
        hModelRatio->Write();
        if (gExpRatio != nullptr) {
            gExpRatio->Write();
        }
        subfigures.first[kPionRatioRap][0] = canvases;
    }
    //deleteing all objects to use less memory
/*
    out->Close("R");

    for (int id = 0; id < _N_IDS_; ++id) {
        for (int i = 0; i <= maxHist(ids[id]); ++i) {
            delete H1D_rap[id][i];
            for (int j = 0; j < _N_RAP_; ++j) {
                delete H1D[id][i][j];
                delete H1D_pt[id][i][j];
            }
        }
    }
*/
    return subfigures;
}
