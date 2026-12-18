// Comparison of productions with different settings of the Coulomb afterburner (duration of the simulation, length
// of the time step, spectators, extrapolation of the fireball before freeze-out) or thermodynamic cases, for the same
// parameter sets of the model. For each comparison and parameter set, in <kCompareOut>/<comparison>/<set>/, the
// figures of createParamPlots in testDistmt.cc with all productions in each panel: p_T spectra of pi- and pi+ and the
// ratio pi-/pi+ of the m_T spectra with one column per rapidity slice, and the ratio pi-/pi+ of the rapidity
// distributions. Upper panels: the productions (lines) and the data, lower panels: the data divided by each
// production (markers in the colour of the production, shifted sideways a little so that they do not hide each
// other), with the errors of the data and of the production added in quadrature. The p_T spectra at mid-rapidity also
// without the data and the lower panel (*_pt_midrap_nodata.png).
//
// Run from macro/, where the experimental data files are (see CLAUDE.md):
//   root -l -b -q 'compareSetups.cc("duration")'               one comparison, all parameter sets of its reference
//   root -l -b -q 'compareSetups.cc("all", "H225_E0_D4")'      all comparisons, the given sets (separated by commas)
// The comparisons and the directories of the productions are in comparisons() below: add or change them there.
//
// The spectra of each production and parameter set are filled from its events once and kept in
// <production>/hists/<set>/hists_compare.root, next to hists2.root of testDistmt.cc; they are filled again when the
// events (events.root merged by mergeJobOutput.py) are newer, and always when the jobs are not merged.

#include "testDistmt.cc"

#include <TPRegexp.h>
#include <TParameter.h>
#include <set>

static const TString kBaseDir = lustreUserDir(); // /lustre/hades/user/<user>, or its sshfs mount (lustreRoot.h)
static const TString kCompareOut = kBaseDir + "/compare_b";

// A production: its label in the legend, its directory (whatsin of submitNoNumpy.py) and, if it is to be shown with its
// own parameter set in all figures, that set
struct Setup {
    TString label;
    TString dir;
    TString set = ""; // parameter set of this production in every figure, empty: the parameter set of the figure
};

// A comparison: name (argument of compareSetups and subdirectory of the figures), productions, index of the reference
// production (its parameter sets are the ones drawn when no sets are given) and freeze-out temperature in MeV for the
// parameters written in the figures (0 when it differs between the productions: then it is left out there)
struct Comparison {
    TString name;
    std::vector<Setup> setups;
    int reference;
    double temperature;
};

// Directory of a production, with its parts in the order of the directory name: thermodynamic case aCase (A, B, C),
// aSteps time steps of the length aStepTag (005 = 0.05 fm/c, 01 = 0.1, 02 = 0.2, 10 = 1.0), protons_req aProtonsReq,
// extrapolation of the fireball aExtrapTag, spectators aSpecTag and series aSeries
TString setupDir(TString aCase, int aSteps, TString aStepTag, TString aProtonsReq, TString aExtrapTag, TString aSpecTag,
                 TString aSeries)
{
    return Form("%s/HubbDeltCase%s_%isteps%s_protons_req_%s_histsHamiltonian_%s_%s"
                "_interpolationLightCone_fixes_substeps_smoothed_Tf30_%s",
                kBaseDir.Data(), aCase.Data(), aSteps, aStepTag.Data(), aProtonsReq.Data(), aExtrapTag.Data(),
                aSpecTag.Data(), aSeries.Data());
}

// Freeze-out temperatures (MeV) of the thermodynamic cases, as in fomodel/SR_case<A,B,C>.ini
static const double kTempCaseA = 49.63, kTempCaseB = 70.3, kTempCaseC = 63.1;

std::vector<Comparison> comparisons()
{
    // Series _e (after the fix of the hypercube volume in Model_SR::SetR), fireball extrapolated with the flow
    // velocity and at rest before the expansion, except in the comparison of the extrapolations; case B (protons_req
    // 110.9), except in the comparison of the cases
    const TString flowRest = "exptrapFireballFlowRestBefore";
    const Setup noEM{"No EM interaction", setupDir("B", 0, "01", "110.9", flowRest, "useExtrapSpec", "e")};
    return {
        // Duration of the simulation, with steps of 0.1 fm/c
        {"duration",
         {noEM,
          {"100 steps (10 fm/#it{c})", setupDir("B", 100, "01", "110.9", flowRest, "useExtrapSpec", "e")},
          {"500 steps (50 fm/#it{c})", setupDir("B", 500, "01", "110.9", flowRest, "useExtrapSpec", "e")},
          {"1000 steps (100 fm/#it{c})", setupDir("B", 1000, "01", "110.9", flowRest, "useExtrapSpec", "e")},
          {"2000 steps (200 fm/#it{c})", setupDir("B", 2000, "01", "110.9", flowRest, "useExtrapSpec", "e")}},
         0, kTempCaseB},
        // Length of the time step, with the same duration of 100 fm/c
        {"stepsize",
         {noEM,
          {"2000 #times 0.05 fm/#it{c}", setupDir("B", 2000, "005", "110.9", flowRest, "useExtrapSpec", "e")},
          {"1000 #times 0.1 fm/#it{c}", setupDir("B", 1000, "01", "110.9", flowRest, "useExtrapSpec", "e")},
          {"500 #times 0.2 fm/#it{c}", setupDir("B", 500, "02", "110.9", flowRest, "useExtrapSpec", "e")},
          {"100 #times 1.0 fm/#it{c}", setupDir("B", 100, "10", "110.9", flowRest, "useExtrapSpec", "e")}},
         1, kTempCaseB},
        // Spectators, with 1000 steps of 0.1 fm/c
        {"spectators",
         {noEM,
          {"With spectators", setupDir("B", 1000, "01", "110.9", flowRest, "useExtrapSpec", "e")},
          {"Without spectators", setupDir("B", 1000, "01", "110.9", flowRest, "noSpec", "e")}},
         0, kTempCaseB},
        // Extrapolation of the fireball before freeze-out, with 1000 steps of 0.1 fm/c
        {"extrapolation",
         {noEM,
          {"Own velocity", setupDir("B", 1000, "01", "110.9", "exptrapFireball", "useExtrapSpec", "e")},
          {"Own velocity, no spectators", setupDir("B", 1000, "01", "110.9", "exptrapFireball", "nopSpec", "e")},
          {"Flow velocity", setupDir("B", 1000, "01", "110.9", "exptrapFireballFlow", "useExtrapSpec", "e")},
          {"Flow, rest before expansion", setupDir("B", 1000, "01", "110.9", flowRest, "useExtrapSpec", "e")}},
         1, kTempCaseB},
        // Thermodynamic cases (freeze-out temperature, chemical potentials and protons_req), with 1000 steps of
        // 0.1 fm/c, in the order of the temperature, each with its main parameter set (submitNoNumpy.py; epsilon = 0
        // in all of them). The figures are in cases/<set of case B>.
        {"cases",
         {{TString::Format("#it{T} = %.1f MeV, #it{H} = 0.010, #delta = 0.2", kTempCaseA),
           setupDir("A", 1000, "01", "120.8", flowRest, "useExtrapSpec", "e"), "H100_E0_D2"},
          {TString::Format("#it{T} = %.1f MeV, #it{H} = 0.016, #delta = 0.4", kTempCaseC),
           setupDir("C", 1000, "01", "67.8", flowRest, "useExtrapSpec", "e"), "H160_E0_D4"},
          {TString::Format("#it{T} = %.1f MeV, #it{H} = 0.0225, #delta = 0.4", kTempCaseB),
           setupDir("B", 1000, "01", "110.9", flowRest, "useExtrapSpec", "e"), "H225_E0_D4"}},
         2, 0},
    };
}

// Colours of the productions, in the order of the comparison
static const Int_t kSetupColors[] = {kBlack, kRed - 4, kAzure + 2, kGreen + 2, kOrange + 1, kViolet + 1, kGray + 1};
static const Int_t kNSetupColors = sizeof(kSetupColors) / sizeof(kSetupColors[0]);

// ---------------------------------------------------------------------------------------------------------------------
// Parameter sets and their events

// Parameter set from its name H<H*10^4>_E<|int(eps*11)|>_D<int(delta*11)> (submitNoNumpy.py; epsilon <= 0)
StructParams paramsFromSet(const TString &set)
{
    TObjArray *tokens = set.Tokenize("_");
    TString strH = ((TObjString *) tokens->At(0))->String();
    TString strE = ((TObjString *) tokens->At(1))->String();
    TString strD = ((TObjString *) tokens->At(2))->String();
    delete tokens;
    // int(x*11) for x a multiple of 0.1 lies in (11x - 1, 11x]: rounding n*10/11 up gives 10x
    auto fromElevenths = [](const TString &s) { return TMath::Ceil(TString(s(1, s.Length())).Atoi() * 10. / 11. - 1e-9) / 10.; };
    return StructParams{strH, strE, strD, (Float_t)(TString(strH(1, strH.Length())).Atoi() / 10000.),
                        (Float_t)(-fromElevenths(strE)), (Float_t)fromElevenths(strD)};
}

// Parameter sets with events in a production: merged (<set>/events.root) or job directories (<set>_file<N>/sr/), and
// for each the largest job number
std::map<TString, int> setsOf(const TString &dir)
{
    std::map<TString, int> sets;
    void *dirp = gSystem->OpenDirectory(dir);
    if (dirp == nullptr) {
        return sets;
    }
    TPRegexp re("^(H[^_]+_E[^_]+_D[^_]+)(_file([0-9]+))?$");
    while (const char *entry = gSystem->GetDirEntry(dirp)) {
        TObjArray *m = re.MatchS(entry);
        if (m->GetLast() >= 1) {
            TString set = ((TObjString *) m->At(1))->String();
            if (m->GetLast() >= 3) {
                int job = ((TObjString *) m->At(3))->String().Atoi();
                if (!gSystem->AccessPathName(Form("%s/%s/sr/event000.root", dir.Data(), entry))) {
                    sets[set] = TMath::Max(sets.count(set) ? sets[set] : 0, job);
                }
            } else if (!gSystem->AccessPathName(Form("%s/%s/events.root", dir.Data(), set.Data()))) {
                if (!sets.count(set)) sets[set] = 0;
            }
        }
        delete m;
    }
    gSystem->FreeDirectory(dirp);
    return sets;
}

Long_t modificationTime(const TString &path)
{
    FileStat_t st;
    return gSystem->GetPathInfo(path, st) == 0 ? st.fMtime : -1;
}

// Spectra of one production and parameter set: p_T and m_T (weighted with 1/m_T^2) of pi- and pi+ in the rapidity
// slices and their rapidity distributions, normalised per event as in figure_distmt2
struct SetupHists {
    Int_t events = 0;
    TH1D *pt[2][_N_RAP_];
    TH1D *mt[2][_N_RAP_];
    TH1D *rap[2];
};

static const char *kPionTxt[2] = {"m211", "211"};
static const Int_t kPionPid[2] = {-211, 211};

bool readCache(const TString &cache, const TString &tag, SetupHists &h)
{
    TFile *f = TFile::Open(cache, "READ");
    if (f == nullptr || f->IsZombie()) {
        return false;
    }
    auto *events = (TParameter<Int_t> *) f->Get("events");
    bool ok = events != nullptr;
    for (int k = 0; k < 2 && ok; ++k) {
        for (int j = 0; j < _N_RAP_ && ok; ++j) {
            h.pt[k][j] = (TH1D *) f->Get(Form("pt_pid%s_%s", kPionTxt[k], rapRange[j].Data()));
            h.mt[k][j] = (TH1D *) f->Get(Form("mt_pid%s_%s", kPionTxt[k], rapRange[j].Data()));
            ok = h.pt[k][j] != nullptr && h.mt[k][j] != nullptr;
        }
        h.rap[k] = ok ? (TH1D *) f->Get(Form("rap_pid%s", kPionTxt[k])) : nullptr;
        ok = ok && h.rap[k] != nullptr;
    }
    if (!ok) {
        delete f;
        return false;
    }
    h.events = events->GetVal();
    for (int k = 0; k < 2; ++k) {
        for (int j = 0; j < _N_RAP_; ++j) {
            for (TH1D **p : {&h.pt[k][j], &h.mt[k][j]}) {
                (*p)->SetDirectory(nullptr);
                (*p)->SetName(TString((*p)->GetName()) + "_" + tag);
            }
        }
        h.rap[k]->SetDirectory(nullptr);
        h.rap[k]->SetName(TString(h.rap[k]->GetName()) + "_" + tag);
    }
    delete f;
    return true;
}

// Fills the spectra of the production dir for the parameter set set (with jobs up to maxJob), or reads them from the cache
SetupHists setupHists(const TString &dir, const TString &set, int maxJob, const TString &tag)
{
    SetupHists h;
    const TString merged = Form("%s/%s/events.root", dir.Data(), set.Data());
    const TString cacheDir = Form("%s/hists/%s", dir.Data(), set.Data());
    const TString cache = cacheDir + "/hists_compare.root";
    const bool isMerged = !gSystem->AccessPathName(merged);
    if (isMerged && modificationTime(cache) > modificationTime(merged) && readCache(cache, tag, h)) {
        cout << tag << ": " << h.events << " events, spectra from " << cache << endl;
        return h;
    }

    for (int k = 0; k < 2; ++k) {
        for (int j = 0; j < _N_RAP_; ++j) {
            h.pt[k][j] = new TH1D(Form("pt_pid%s_%s", kPionTxt[k], rapRange[j].Data()), "", PtBins, PtMin, PtMax);
            h.mt[k][j] = new TH1D(Form("mt_pid%s_%s", kPionTxt[k], rapRange[j].Data()), "", XBins, XMin, XMax);
        }
        h.rap[k] = new TH1D(Form("rap_pid%s", kPionTxt[k]), "", rapBins, rapMin, rapMax);
    }
    for (int k = 0; k < 2; ++k) {
        for (int j = 0; j < _N_RAP_; ++j) {
            for (TH1D *p : {h.pt[k][j], h.mt[k][j]}) {
                p->Sumw2();
                p->SetDirectory(nullptr);
            }
        }
        h.rap[k]->Sumw2();
        h.rap[k]->SetDirectory(nullptr);
    }

    static ParticleCoor Particle;
    static StructParticle ParticleStruct;
    TString source = eventSource(dir, set, maxJob, 1);
    TChain *chain = events2chainBatch(source, maxJob, 1, &ParticleStruct, &h.events);
    const Long64_t entries = chain->GetEntries();
    for (Long64_t i = 0; i < entries; ++i) {
        chain->GetEntry(i);
        Particle.FromStruct(ParticleStruct);
        int k = Particle.pid == -211 ? 0 : (Particle.pid == 211 ? 1 : -1);
        if (k < 0 || Particle.E() == Particle.Pz()) continue;
        double rap = 0.5 * TMath::Log((Particle.E() + Particle.Pz()) / (Particle.E() - Particle.Pz()));
        double pt = TMath::Sqrt(Particle.Px() * Particle.Px() + Particle.Py() * Particle.Py()) * 1000.;
        double m0 = Particle.GetMass() * 1000.;
        double mt = TMath::Sqrt(m0 * m0 + pt * pt);
        if (!TMath::Finite(mt)) continue;
        int j = getRapBin(rap);
        if (j != -1) {
            h.pt[k][j]->Fill(pt);
            h.mt[k][j]->Fill(mt - m0, 1. / (mt * mt));
        }
        h.rap[k]->Fill(rap);
    }
    delete chain;
    cout << tag << ": " << h.events << " events" << endl;
    if (h.events <= 0) {
        return h;
    }

    const double dRap = (rapMax - rapMin) / rapBins;
    for (int k = 0; k < 2; ++k) {
        for (int j = 0; j < _N_RAP_; ++j) {
            h.pt[k][j]->Scale(1. / (h.events * dRap * h.pt[k][j]->GetBinWidth(1)));
            h.mt[k][j]->Scale(1. / (h.events * dRap * h.mt[k][j]->GetBinWidth(1)));
        }
        h.rap[k]->Scale(1. / (h.events * dRap));
    }

    RootUtils::checkAndCreateDir(cacheDir.Data());
    TFile f(cache, "RECREATE");
    TParameter<Int_t>("events", h.events).Write();
    for (int k = 0; k < 2; ++k) {
        for (int j = 0; j < _N_RAP_; ++j) {
            h.pt[k][j]->Write();
            h.mt[k][j]->Write();
        }
        h.rap[k]->Write();
    }
    f.Close();
    for (int k = 0; k < 2; ++k) {
        for (int j = 0; j < _N_RAP_; ++j) {
            for (TH1D *p : {h.pt[k][j], h.mt[k][j]}) p->SetName(TString(p->GetName()) + "_" + tag);
        }
        h.rap[k]->SetName(TString(h.rap[k]->GetName()) + "_" + tag);
    }
    return h;
}

// ---------------------------------------------------------------------------------------------------------------------
// Figures

// One column of a figure: the curves of the productions (nullptr for a missing one), the data (TH1 or TGraph,
// may be nullptr) and the label of the column (rapidity range or centrality)
struct Column {
    std::vector<TH1D *> curves;
    TObject *data;
    TString label;
};

// Layout of a figure: axis titles and range, upper limit of the upper panels relative to the highest curve or point,
// positions (NDC of the pad) of the labels
struct FigureStyle {
    TString xtitle, ytitle, particle;
    double xmin, xmax;
    double headroom;
    bool ratioLayout; // labels as in make_ratio_figure (column label and particle on the right), else as in make_figure
};

// Points of the data (TH1 or TGraph) in [xmin, xmax] with a positive value: x, y and the error of y
struct DataPoint {
    double x, y, ey;
};
std::vector<DataPoint> dataPoints(TObject *data, double xmin, double xmax)
{
    std::vector<DataPoint> points;
    if (auto *hd = dynamic_cast<TH1 *>(data)) {
        for (int i = 1; i <= hd->GetNbinsX(); ++i) {
            points.push_back({hd->GetBinCenter(i), hd->GetBinContent(i), hd->GetBinError(i)});
        }
    } else if (auto *gd = dynamic_cast<TGraph *>(data)) {
        for (int i = 0; i < gd->GetN(); ++i) {
            points.push_back({gd->GetX()[i], gd->GetY()[i], TMath::Max(0., gd->GetErrorY(i))});
        }
    }
    // no std::erase_if: ROOT at GSI is built with C++17
    points.erase(std::remove_if(points.begin(), points.end(),
                                [&](const DataPoint &p) { return p.x < xmin || p.x > xmax || !(p.y > 0); }),
                 points.end());
    return points;
}

// Ratio of the data to a production at the points of the data, with the production interpolated linearly between
// its bin centres (as the curve is drawn) and the errors of both added in quadrature; points where one of the two bins
// of the interpolation is empty or the error of the interpolated production exceeds 50% are left out. The points are shifted by aShift times the distance to the
// nearest neighbouring point of the data, so that the markers of the productions do not hide each other.
TGraphErrors *dataRatioGraph(const std::vector<DataPoint> &points, TH1D *h, double aShift)
{
    TGraphErrors *g = new TGraphErrors();
    const TAxis *axis = h->GetXaxis();
    for (size_t i = 0; i < points.size(); ++i) {
        const DataPoint &p = points[i];
        if (p.x < axis->GetBinCenter(1) || p.x >= axis->GetBinCenter(h->GetNbinsX())) continue;
        int b = axis->FindFixBin(p.x);
        if (p.x < axis->GetBinCenter(b)) --b;
        const double c0 = h->GetBinContent(b), c1 = h->GetBinContent(b + 1);
        if (!(c0 > 0) || !(c1 > 0)) continue;
        const double w1 = (p.x - axis->GetBinCenter(b)) / (axis->GetBinCenter(b + 1) - axis->GetBinCenter(b));
        const double m = (1 - w1) * c0 + w1 * c1;
        const double em = TMath::Sqrt(TMath::Power((1 - w1) * h->GetBinError(b), 2) + TMath::Power(w1 * h->GetBinError(b + 1), 2));
        if (em > 0.5 * m) continue;
        double spacing = axis->GetBinWidth(1);
        if (points.size() > 1) {
            spacing = TMath::Infinity();
            if (i > 0) spacing = TMath::Min(spacing, p.x - points[i - 1].x);
            if (i + 1 < points.size()) spacing = TMath::Min(spacing, points[i + 1].x - p.x);
        }
        const double r = p.y / m;
        const int n = g->GetN();
        g->SetPoint(n, p.x + aShift * spacing, r);
        g->SetPointError(n, 0, r * TMath::Sqrt(TMath::Power(p.ey / p.y, 2) + TMath::Power(em / m, 2)));
    }
    return g;
}

// aWithRatio: with the lower panels (HADES / model); without them, the upper panels alone, with the x axis below them
// and the frames, labels and texts of the same size as in the figures with the lower panels
void drawComparisonFigure(const Comparison &comparison, const std::vector<int> &present, const std::vector<Column> &columns,
                          const FigureStyle &style, const TString &strParam, const TString &fileName,
                          bool aWithRatio = true)
{
    const int nx = columns.size();
    const int np = present.size();

    // Common ranges of the columns, from the bins and points with statistical errors below 25% (all of them if there
    // are none): upper panels from 0 to above the highest curve or data point, lower panels around the ratios and 1
    const double maxError = 0.25;
    double ymax = 0;
    std::vector<double> precise, all;
    std::vector<std::vector<TGraphErrors *>> ratios(nx);
    for (int ix = 0; ix < nx; ++ix) {
        const Column &col = columns[ix];
        for (int s : present) {
            TH1D *h = col.curves[s];
            for (int i = h->FindBin(style.xmin + 1e-9); i <= h->FindBin(style.xmax - 1e-9); ++i) {
                if (h->GetBinError(i) <= maxError * h->GetBinContent(i)) ymax = TMath::Max(ymax, h->GetBinContent(i));
            }
        }
        if (auto *hd = dynamic_cast<TH1 *>(col.data)) ymax = TMath::Max(ymax, maxWithError(hd));
        if (auto *gd = dynamic_cast<TGraph *>(col.data)) ymax = TMath::Max(ymax, maxWithError(gd));
        ratios[ix].assign(comparison.setups.size(), nullptr);
        if (col.data == nullptr) continue;
        const std::vector<DataPoint> points = dataPoints(col.data, style.xmin, style.xmax);
        for (int ip = 0; ip < np; ++ip) {
            const int s = present[ip];
            // markers of the productions spread over 40% of the distance between the points of the data
            const double shift = np > 1 ? 0.4 * (ip - 0.5 * (np - 1)) / (np - 1) : 0.;
            TGraphErrors *g = dataRatioGraph(points, col.curves[s], shift);
            ratios[ix][s] = g;
            for (int i = 0; i < g->GetN(); ++i) {
                all.push_back(g->GetY()[i]);
                if (g->GetEY()[i] <= maxError * g->GetY()[i]) precise.push_back(g->GetY()[i]);
            }
        }
    }
    if (ymax <= 0) { // no bin precise enough: the highest bin of the curves
        for (const Column &col : columns) {
            for (int s : present) {
                TH1D *h = col.curves[s];
                for (int i = h->FindBin(style.xmin + 1e-9); i <= h->FindBin(style.xmax - 1e-9); ++i) {
                    ymax = TMath::Max(ymax, h->GetBinContent(i));
                }
            }
        }
    }
    const std::vector<double> &used = precise.empty() ? all : precise;
    double rlo = 1, rhi = 1;
    for (double r : used) {
        rlo = TMath::Min(rlo, r);
        rhi = TMath::Max(rhi, r);
    }
    const double span = TMath::Max(rhi - rlo, 0.1);
    rlo = TMath::Max(0., rlo - 0.15 * span);
    rhi += 0.15 * span;

    // Without the lower panels the upper pad fills a lower canvas: kUpHeight is the height of the upper pad of
    // decorate_twopanels in pixels (fraction 0.62625 of 500), kHeightAlone the height of the canvas without the lower
    // panels. Text sizes, relative to the pad height, are scaled by textScale, and the vertical positions (NDC of the
    // pad) are mapped by yPos so that they keep their place relative to the frame.
    const double kUpHeight = 500 * 0.62625, kHeightAlone = 380;
    const double kTopMargin = 0.074, kTopAlone = kTopMargin * kUpHeight / kHeightAlone;
    const double kBottomAlone = 1 - kTopAlone - (1 - kTopMargin) * kUpHeight / kHeightAlone;
    const double textScale = aWithRatio ? 1. : kUpHeight / kHeightAlone;
    auto yPos = [&](double y) { return aWithRatio ? y : kBottomAlone + y * textScale; };

    // A single column is wider, with room for the legend and the parameters above the curves (the texts keep their
    // size, which is relative to the height of the pads)
    TCanvas *c = new TCanvas(Form("compare_%s_%s", comparison.name.Data(), gSystem->BaseName(fileName)), "", 0, 0,
                             nx > 1 ? 375 * nx : 600, aWithRatio ? 500 : kHeightAlone);
    for (int ix = 0; ix < nx; ++ix) {
        const Column &col = columns[ix];
        TH1D *first = col.curves[present[0]];
        // Primer of the lower panel with the binning of the curves (decorate_twopanels transfers the x range in bins)
        TH2F *primer = new TH2F(Form("%s_primer_%s", first->GetName(), comparison.name.Data()), "", first->GetNbinsX(),
                                first->GetXaxis()->GetXmin(), first->GetXaxis()->GetXmax(), 100, rlo, rhi);
        first->GetXaxis()->SetRangeUser(style.xmin, style.xmax);
        primer->GetXaxis()->SetRangeUser(style.xmin, style.xmax);
        vector<TVirtualPad *> pads = decorate_twopanels(first, primer, "hist c", style.xtitle, style.ytitle,
                                                        "HADES / model", false, 1, 0, 1001,
                                                        -1e8, -1e8, 0.1); // margins as in figure_distmt2
        primer->GetYaxis()->SetNdivisions(505);
        first->SetMaximum(style.headroom * ymax);
        first->SetMinimum(0);
        first->GetYaxis()->ChangeLabelByValue(0., -1, -1, 31); // above the lower edge, not cut by the lower panel
        if (!style.ratioLayout) first->GetYaxis()->SetTitleOffset(1.6); // as the p_T spectra of make_figure
        if (!aWithRatio) {
            pads[1]->SetPad(0, 0, 1, 1);
            pads[1]->SetTopMargin(kTopAlone);
            pads[1]->SetBottomMargin(kBottomAlone);
            for (TAxis *axis : {first->GetXaxis(), first->GetYaxis()}) {
                axis->SetLabelSize(0.06 * textScale);
                axis->SetTitleSize(0.07 * textScale);
            }
        }

        pads[1]->cd();
        for (int s : present) {
            TH1D *h = col.curves[s];
            h->SetLineColor(kSetupColors[s % kNSetupColors]);
            h->SetLineWidth(LINE_WIDTH);
            if (h != first) h->Draw("hist c same");
        }
        if (col.data != nullptr) {
            if (auto *hd = dynamic_cast<TH1 *>(col.data)) hd->SetMarkerStyle(8);
            if (auto *gd = dynamic_cast<TGraph *>(col.data)) gd->SetMarkerStyle(8);
            col.data->Draw("p same");
        }
        if (style.ratioLayout) {
            setOPT_text2(style.particle.Data(), 0.7, yPos(0.4761821), 0.9, yPos(0.656007), kBlack, 0.1 * textScale);
            setOPT_text2(col.label.Data(), 0.7, yPos(0.85), 0.9, yPos(0.95), 9, 0.039 * textScale);
        } else {
            setOPT_text2(style.particle.Data(), 0.8, yPos(0.4761821), 0.9, yPos(0.656007), kBlack, 0.1 * textScale);
            setOPT_text2(col.label.Data(), 0.25, yPos(0.85), 0.45, yPos(0.95), 9, 0.039 * textScale);
        }
        // Parameters in the first column, legend in the second one (in the first one if it is the only one)
        if (ix == 0) {
            if (nx > 1) {
                setOPT_text2(strParam, 0.6, yPos(0.6), 0.7, yPos(0.7), kBlack, 0.035 * textScale);
            } else {
                setOPT_text2(strParam, 0.62, yPos(0.72), 0.72, yPos(0.82), kBlack, 0.035 * textScale);
            }
        }
        if (ix == TMath::Min(1, nx - 1)) {
            const int n = present.size() + (col.data != nullptr ? 1 : 0);
            const double y2 = nx > 1 ? 0.84 : 0.83;
            // further left with long labels (as those with the parameters), which would otherwise leave the frame
            bool longLabels = false;
            for (int s : present) longLabels = longLabels || comparison.setups[s].label.Length() > 35;
            const double x1 = nx > 1 ? (longLabels ? 0.42 : 0.5) : 0.27;
            TLegend *legend = new TLegend(x1, yPos(y2 - 0.055 * n), x1 + 0.35, yPos(y2), "", "brNDC");
            legend->SetBorderSize(0);
            legend->SetFillStyle(0);
            legend->SetTextFont(42);
            legend->SetTextSize(0.035 * textScale);
            for (int s : present) legend->AddEntry(col.curves[s], comparison.setups[s].label, "l");
            if (col.data != nullptr) legend->AddEntry(col.data, "HADES", "p");
            legend->Draw();
        }

        if (!aWithRatio) {
            c->cd();
            pads[1]->SetPad(1.0 * ix / nx, 0, 1.0 * (ix + 1) / nx, 1);
            pads[1]->Draw();
            continue;
        }

        pads[2]->cd();
        TLine *one = new TLine(style.xmin, 1, style.xmax, 1);
        one->SetLineStyle(2);
        one->SetLineColor(kGray + 2);
        one->Draw();
        for (int s : present) {
            TGraphErrors *g = ratios[ix][s];
            if (g == nullptr || g->GetN() == 0) continue;
            const Int_t color = kSetupColors[s % kNSetupColors];
            g->SetMarkerStyle(20);
            g->SetMarkerSize(0.8);
            g->SetMarkerColor(color);
            g->SetLineColor(color);
            g->Draw("p same");
        }

        c->cd(); // drawColumn draws the pads into the current pad
        drawColumn(pads[1], pads[2], ix, nx);
    }
    c->SaveAs(fileName);
}

// Figures of one comparison and parameter set (a production with its own parameter set, Setup::set, shows that one)
void compareSet(const Comparison &comparison, const TString &set, const std::vector<std::map<TString, int>> &setsOfSetups)
{
    StructParams param = paramsFromSet(set);
    std::vector<int> present;
    std::vector<SetupHists> hists(comparison.setups.size());
    bool otherSets = false; // productions with a parameter set other than set: no parameters written in the figures
    for (size_t s = 0; s < comparison.setups.size(); ++s) {
        const Setup &setup = comparison.setups[s];
        const TString setupSet = setup.set.IsNull() ? set : setup.set;
        if (!setsOfSetups[s].count(setupSet)) {
            cout << "WARNING: " << comparison.name << ", " << setupSet << ": no events in " << setup.dir << ", \""
                 << setup.label << "\" left out" << endl;
            continue;
        }
        hists[s] = setupHists(setup.dir, setupSet, setsOfSetups[s].at(setupSet),
                              Form("%s_%s_%zu", comparison.name.Data(), set.Data(), s));
        if (hists[s].events > 0) {
            present.push_back(s);
            if (setupSet != set) otherSets = true;
        }
    }
    if (present.empty()) {
        cout << "WARNING: " << comparison.name << ", " << set << ": no events in any production, no figures" << endl;
        return;
    }

    const TString outDir = Form("%s/%s/%s", kCompareOut.Data(), comparison.name.Data(), set.Data());
    RootUtils::checkAndCreateDir(outDir.Data());
    // as paramText of figure_distmt2.C, without the temperature when it differs between the productions, and none when
    // the parameter sets differ (they are then in the labels of the productions)
    const TString strParam = otherSets                     ? TString("")
                             : comparison.temperature > 0 ? paramText(comparison.temperature, param)
                                                          : TString(Form("#splitline{%s %.4f,}{%s %.1f, %s %.1f}", "H = ",
                                                                         param.hubble, "#delta = ", param.delta,
                                                                         "#varepsilon = ", param.epsilon));
    const size_t nSetups = comparison.setups.size();

    // Experimental data, from the current directory
    TFile *expFilePt[2] = {nullptr, nullptr};
    for (int k = 0; k < 2; ++k) {
        if (gSystem->AccessPathName(expFilePtName[k])) {
            cout << "WARNING: " << expFilePtName[k] << " not found, p_T spectra without experimental data" << endl;
        } else {
            expFilePt[k] = TFile::Open(expFilePtName[k]);
        }
    }
    TFile *expFilePiM = gSystem->AccessPathName("pionsNeg2.root") ? nullptr : TFile::Open("pionsNeg2.root");
    TFile *expFilePiP = gSystem->AccessPathName("pionsPos2.root") ? nullptr : TFile::Open("pionsPos2.root");
    TFile *expFileRap = gSystem->AccessPathName(expFileRapName) ? nullptr : TFile::Open(expFileRapName);

    // p_T spectra of pi- and pi+
    for (int k = 0; k < 2; ++k) {
        std::vector<Column> columns;
        for (int j : rapOrder) {
            Column col{std::vector<TH1D *>(nSetups, nullptr), readExpSpectrum(expFilePt[k], graphNamePt(j)), rapName[j]};
            for (int s : present) col.curves[s] = hists[s].pt[k][j];
            columns.push_back(col);
        }
        FigureStyle style{"#it{p}_{T} [MeV/#it{c}]", "d^{2}#it{N}/d#it{p}_{T}d#it{y} [(MeV/#it{c})^{-1}]",
                          partNames[k], PtMin, PtMax, 1.25, false};
        drawComparisonFigure(comparison, present, columns, style, strParam,
                             outDir + "/pid" + kPionTxt[k] + "_pt_rapslices.png");
        // mid-rapidity (the middle slice in the order of increasing y) without the data and the lower panel
        // (more room above the curves: in a single column the legend is above the peak of the spectra)
        Column mid = columns[_N_RAP_ / 2];
        mid.data = nullptr;
        FigureStyle styleMid = style;
        styleMid.headroom = 1.9;
        drawComparisonFigure(comparison, present, {mid}, styleMid, strParam,
                             outDir + "/pid" + kPionTxt[k] + "_pt_midrap_nodata.png", false);
    }

    // Ratio pi-/pi+ of the m_T spectra
    {
        std::vector<Column> columns;
        for (int j : rapOrder) {
            Column col{std::vector<TH1D *>(nSetups, nullptr),
                       expPionRatio(expFilePiM, expFilePiP, graphName[j], Form("exp_mt_ratio_%s_%s_%s", comparison.name.Data(), set.Data(), rapRange[j].Data())),
                       rapName[j]};
            for (int s : present) {
                TH1D *h = (TH1D *) hists[s].mt[0][j]->Clone(TString(hists[s].mt[0][j]->GetName()) + "_ratio");
                h->Divide(hists[s].mt[1][j]);
                col.curves[s] = h;
            }
            columns.push_back(col);
        }
        FigureStyle style{"#it{m}_{T}#minus#it{m}_{0} [MeV/#it{c^{2}}]", pionRatioName, pionRatioName, XMin, XMaxRatio, 1.3, true};
        drawComparisonFigure(comparison, present, columns, style, strParam,
                             outDir + "/pid" + subfigureTxt(kPionRatio) + "_mt_rapslices.png");
    }

    // Ratio pi-/pi+ of the rapidity distributions
    {
        Column col{std::vector<TH1D *>(nSetups, nullptr),
                   expPionRatioRap(expFileRap, Form("exp_rap_ratio_%s_%s", comparison.name.Data(), set.Data())), expCentralityRap};
        for (int s : present) {
            TH1D *h = (TH1D *) hists[s].rap[0]->Clone(TString(hists[s].rap[0]->GetName()) + "_ratio");
            h->Divide(hists[s].rap[1]);
            col.curves[s] = h;
        }
        FigureStyle style{"#it{y}_{cm}", pionRatioName, pionRatioName, YMinRatio, YMaxRatio, 2.4, true};
        drawComparisonFigure(comparison, present, {col}, style, strParam, outDir + "/pid" + subfigureTxt(kPionRatio) + "_y.png");
    }
}

// aComparison: name of a comparison in comparisons(), or "all"; aSets: parameter sets separated by commas, or empty for
// all the sets with events of the reference production
void compareSetups(TString aComparison = "all", TString aSets = "")
{
    gStyle->SetOptStat(0);
    gStyle->SetOptTitle(0);
    gROOT->ForceStyle();

    bool found = false;
    for (const Comparison &comparison : comparisons()) {
        if (aComparison != "all" && aComparison != comparison.name) continue;
        found = true;
        cout << endl << "Comparison " << comparison.name << endl;
        std::vector<std::map<TString, int>> setsOfSetups;
        for (const Setup &setup : comparison.setups) {
            setsOfSetups.push_back(setsOf(setup.dir));
            if (setsOfSetups.back().empty()) {
                cout << "WARNING: no parameter sets with events in " << setup.dir << endl;
            }
        }
        std::vector<TString> sets;
        if (!comparison.setups[comparison.reference].set.IsNull()) {
            // parameter sets fixed for the productions: one set of figures, named after the set of the reference
            sets.push_back(comparison.setups[comparison.reference].set);
        } else if (aSets.IsNull()) {
            for (auto &[set, maxJob] : setsOfSetups[comparison.reference]) sets.push_back(set);
        } else {
            TObjArray *tokens = aSets.Tokenize(",");
            for (TObject *t : *tokens) sets.push_back(((TObjString *) t)->String().Strip(TString::kBoth));
            delete tokens;
        }
        if (sets.empty()) {
            cout << "WARNING: " << comparison.name << ": no parameter sets" << endl;
        }
        for (const TString &set : sets) {
            compareSet(comparison, set, setsOfSetups);
        }
    }
    if (!found) {
        cout << "Unknown comparison " << aComparison << ", known:";
        for (const Comparison &comparison : comparisons()) cout << " " << comparison.name;
        cout << " all" << endl;
    }
}
