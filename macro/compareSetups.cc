// Comparison of productions with different settings of the Coulomb afterburner (duration of the simulation, length
// of the time step, spectators, extrapolation of the fireball before freeze-out) or thermodynamic cases, for the same
// parameter sets of the model. For each comparison and parameter set, in <kCompareOut>/<comparison>/<set>/, the
// figures of createParamPlots in testDistmt.cc with all productions in each panel: p_T spectra of pi- and pi+ at
// mid-rapidity (the only ones published by HADES), the ratio pi-/pi+ of the m_T spectra with one column per rapidity
// slice and the ratio pi-/pi+ of the rapidity distributions as the sixth panel (in two rows of three, labelled (a) to
// (f)), and the ratio pi-/pi+ of the rapidity distributions alone. Upper panels: the productions (lines) and the data,
// lower panels: the data divided by each production at the points of the data (lines, in the colour of the
// production). The productions differ in colour (colour-blind safe) and, also for printing in black and white, in the
// dash patterns of their lines (solid for the first; the data: closed markers with error bars, not connected). The p_T
// spectra at mid-rapidity and the ratio pi-/pi+ of the rapidity distributions also without the data and the lower
// panel (*_pt_midrap_nodata.png, *_y_nodata.png). Comparisons can label the productions with the final radius of the
// SR model and write the Q^2 test of the m_T spectra (Q2_mt.txt next to the figures); those with a
// parameter set fixed for each production have their figures in <kCompareOut>/<comparison>/.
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
#include <fstream>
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
// production (its parameter sets are the ones drawn when no sets are given), freeze-out temperature in MeV for the
// parameters written in the figures (0 when it differs between the productions: then it is left out there), whether
// the labels get the final radius of the SR model (finalRadius), and whether the Q^2 test of the m_T spectra is written
// (writeQ2), for the productions and for the further ones in q2Only (not drawn)
struct Comparison {
    TString name;
    std::vector<Setup> setups;
    int reference;
    double temperature;
    bool radiusInLabels = false;
    bool q2 = false;
    std::vector<Setup> q2Only = {};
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
          // for the time being the production without spectators with the fireball extrapolated with the own
          // velocity of the particles (to be replaced by setupDir("B", 1000, "01", "110.9", flowRest, "nopSpec", "e"))
          {"Without spectators", setupDir("B", 1000, "01", "110.9", "exptrapFireball", "nopSpec", "e")}},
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
        // 0.1 fm/c, in the order of the temperature, after case B without EM interaction (as in the other comparisons),
        // each with its main parameter set (submitNoNumpy.py), labelled with the temperature (the final radius only in
        // Q2_mt.txt), with Q^2 of the m_T spectra. The figures are in cases/, not in a directory of a parameter set.
        {"cases",
         {{TString::Format("#it{T} = %.1f MeV, no EM interaction", kTempCaseB),
           setupDir("B", 0, "01", "110.9", flowRest, "useExtrapSpec", "e"), "H225_E0_D4"},
          {TString::Format("#it{T} = %.1f MeV", kTempCaseA),
           setupDir("A", 1000, "01", "120.8", flowRest, "useExtrapSpec", "e"), "H100_E0_D2"},
          {TString::Format("#it{T} = %.1f MeV", kTempCaseC),
           setupDir("C", 1000, "01", "67.8", flowRest, "useExtrapSpec", "e"), "H160_E0_D4"},
          {TString::Format("#it{T} = %.1f MeV", kTempCaseB),
           setupDir("B", 1000, "01", "110.9", flowRest, "useExtrapSpec", "e"), "H225_E0_D4"}},
         3, 0, false, true},
    };
}

// Colours and line styles of the productions, in the order of the comparison: curveColor and curveLineStyle of
// figure_distmt2.C (solid for the first production)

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
// slices and their rapidity distributions, and m_T of protons (for Q^2), normalised per event as in figure_distmt2
// (without its scale factor)
struct SetupHists {
    Int_t events = 0;
    TH1D *pt[2][_N_RAP_];
    TH1D *mt[2][_N_RAP_];
    TH1D *rap[2];
    TH1D *mtProton[_N_RAP_];
};

static const char *kPionTxt[2] = {"m211", "211"};
static const Int_t kPionPid[2] = {-211, 211};

bool readCache(const TString &cache, SetupHists &h)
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
    for (int j = 0; j < _N_RAP_ && ok; ++j) { // not in caches written before the protons were added: filled again
        h.mtProton[j] = (TH1D *) f->Get(Form("mt_pid2212_%s", rapRange[j].Data()));
        ok = h.mtProton[j] != nullptr;
    }
    if (!ok) {
        delete f;
        return false;
    }
    h.events = events->GetVal();
    for (int k = 0; k < 2; ++k) {
        for (int j = 0; j < _N_RAP_; ++j) {
            h.pt[k][j]->SetDirectory(nullptr);
            h.mt[k][j]->SetDirectory(nullptr);
        }
        h.rap[k]->SetDirectory(nullptr);
    }
    for (int j = 0; j < _N_RAP_; ++j) {
        h.mtProton[j]->SetDirectory(nullptr);
    }
    delete f;
    return true;
}

// Fills the spectra of the production dir for the parameter set set (with jobs up to maxJob), or reads them from the cache
SetupHists loadSetupHists(const TString &dir, const TString &set, int maxJob, const TString &tag)
{
    SetupHists h;
    const TString merged = Form("%s/%s/events.root", dir.Data(), set.Data());
    const TString cacheDir = Form("%s/hists/%s", dir.Data(), set.Data());
    const TString cache = cacheDir + "/hists_compare.root";
    const bool isMerged = !gSystem->AccessPathName(merged);
    if (isMerged && modificationTime(cache) > modificationTime(merged) && readCache(cache, h)) {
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
    for (int j = 0; j < _N_RAP_; ++j) {
        h.mtProton[j] = new TH1D(Form("mt_pid2212_%s", rapRange[j].Data()), "", XBins, XMin, XMax);
        h.mtProton[j]->Sumw2();
        h.mtProton[j]->SetDirectory(nullptr);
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
        int k = Particle.pid == -211 ? 0 : (Particle.pid == 211 ? 1 : (Particle.pid == 2212 ? 2 : -1));
        if (k < 0 || Particle.E() == Particle.Pz()) continue;
        double rap = 0.5 * TMath::Log((Particle.E() + Particle.Pz()) / (Particle.E() - Particle.Pz()));
        double pt = TMath::Sqrt(Particle.Px() * Particle.Px() + Particle.Py() * Particle.Py()) * 1000.;
        double m0 = Particle.GetMass() * 1000.;
        double mt = TMath::Sqrt(m0 * m0 + pt * pt);
        if (!TMath::Finite(mt)) continue;
        int j = getRapBin(rap);
        if (k == 2) {
            if (j != -1) h.mtProton[j]->Fill(mt - m0, 1. / (mt * mt));
            continue;
        }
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
    for (int j = 0; j < _N_RAP_; ++j) {
        h.mtProton[j]->Scale(1. / (h.events * dRap * h.mtProton[j]->GetBinWidth(1)));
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
    for (int j = 0; j < _N_RAP_; ++j) {
        h.mtProton[j]->Write();
    }
    f.Close();
    return h;
}

// Spectra of the production dir for the parameter set set, filled (or read from the cache) once in a run and kept in
// memory for the other comparisons that show them. Each call gets copies, named with tag: the figures change the
// histograms (axis ranges, maxima, label sizes and divisions).
SetupHists setupHists(const TString &dir, const TString &set, int maxJob, const TString &tag)
{
    static std::map<TString, SetupHists> loaded; // key: dir/set:maxJob
    const TString key = Form("%s/%s:%d", dir.Data(), set.Data(), maxJob);
    auto it = loaded.find(key);
    if (it == loaded.end()) {
        it = loaded.emplace(key, loadSetupHists(dir, set, maxJob, tag)).first;
    } else {
        cout << tag << ": " << it->second.events << " events, spectra already read in this run" << endl;
    }
    const SetupHists &orig = it->second;
    SetupHists h;
    h.events = orig.events;
    if (h.events <= 0) return h;
    auto copy = [&](TH1D *aHist) {
        TH1D *c = (TH1D *) aHist->Clone(TString(aHist->GetName()) + "_" + tag);
        c->SetDirectory(nullptr);
        return c;
    };
    for (int k = 0; k < 2; ++k) {
        for (int j = 0; j < _N_RAP_; ++j) {
            h.pt[k][j] = copy(orig.pt[k][j]);
            h.mt[k][j] = copy(orig.mt[k][j]);
        }
        h.rap[k] = copy(orig.rap[k]);
    }
    for (int j = 0; j < _N_RAP_; ++j) {
        h.mtProton[j] = copy(orig.mtProton[j]);
    }
    return h;
}

// Final radius (fm) of the SR model in the production dir for the parameter set set: the radius of the last
// "Round <n>: radius <R> fm" line of Integrator::AdjustRadius in the SLURM log of one of its jobs, the one copied by
// mergeJobOutput.py to <dir>/<set>/, otherwise the first one in <dir>/out/ of a job of the set (each job adjusts the
// radius anew, to within the statistical error of the multiplicity); -1 without such a log
double finalRadius(const TString &dir, const TString &set)
{
    TPRegexp round("Round [0-9]+: radius ([0-9.eE+-]+) fm");
    // radius in the log, -1 if none; with aSetOnly only in the log of a job of the set
    auto radiusIn = [&](const TString &log, bool aSetOnly) {
        std::ifstream in(log.Data());
        std::string line;
        double radius = -1;
        bool ofSet = !aSetOnly;
        while (std::getline(in, line)) {
            TString l(line.c_str());
            if (!ofSet && l.Contains("/" + set + "_file")) ofSet = true;
            TObjArray *m = round.MatchS(l);
            if (m->GetEntriesFast() > 1) radius = ((TObjString *) m->At(1))->String().Atof();
            delete m;
        }
        return ofSet ? radius : -1.;
    };
    for (const auto &[logDir, setOnly] : {std::make_pair(dir + "/" + set, false), std::make_pair(dir + "/out", true)}) {
        void *dirp = gSystem->OpenDirectory(logDir);
        if (dirp == nullptr) continue;
        double radius = -1;
        while (const char *entry = gSystem->GetDirEntry(dirp)) {
            TString name(entry);
            if (!name.BeginsWith("slurm-") || !name.EndsWith(".out")) continue;
            radius = radiusIn(logDir + "/" + name, setOnly);
            if (radius > 0) break;
        }
        gSystem->FreeDirectory(dirp);
        if (radius > 0) return radius;
    }
    cout << "WARNING: no log with the radius of " << set << " in " << dir << endl;
    return -1;
}

// Q^2 test of drawQ2result_j.cc for one spectrum: sum over the bins of the data of ((model - data) / data)^2, the model
// taken in its bin at the bin centre of the data, without bins where data or model are not positive and below aMin
// (m_T - m_0, MeV)
struct QValue {
    double q2 = 0;
    int n = 0;
    void add(const QValue &a) { q2 += a.q2; n += a.n; }
    double q() const { return n > 0 ? TMath::Sqrt(q2 / n) : -1; }
};
QValue testQ2(TH1 *aData, TH1 *aModel, double aMin)
{
    QValue result;
    if (aData == nullptr || aModel == nullptr) return result;
    for (int i = 1; i <= aData->GetNbinsX(); ++i) {
        const double x = aData->GetBinCenter(i), y = aData->GetBinContent(i);
        const double m = aModel->GetBinContent(aModel->FindBin(x));
        if (x < aMin || !(y > 1e-20) || !(m > 1e-20)) continue;
        result.q2 += TMath::Power((m - y) / y, 2);
        ++result.n;
    }
    return result;
}

// Writes to aFile the Q^2 test of the m_T spectra (0-10%, the 5 rapidity slices) of pi-, pi+ and protons for the
// productions (label without TLatex, final radius, spectra), pions from 400 MeV and from 0
void writeQ2(const TString &aFile, const std::vector<TString> &aLabels, const std::vector<TString> &aSets,
             const std::vector<double> &aRadii, const std::vector<SetupHists> &aHists, const std::vector<TString> &aDirs)
{
    const char *expFileName[3] = {"pionsNeg2.root", "pionsPos2.root", "protons3.root"};
    TFile *expFile[3];
    TH1 *data[3][_N_RAP_];
    for (int k = 0; k < 3; ++k) {
        expFile[k] = gSystem->AccessPathName(expFileName[k]) ? nullptr : TFile::Open(expFileName[k]);
        if (expFile[k] == nullptr) cout << "WARNING: " << expFileName[k] << " not found, Q^2 without it" << endl;
        for (int j = 0; j < _N_RAP_; ++j) {
            data[k][j] = expFile[k] != nullptr ? dynamic_cast<TH1 *>(expFile[k]->Get(graphName[j])) : nullptr;
        }
    }
    FILE *out = fopen(aFile.Data(), "w");
    if (out == nullptr) {
        cout << "WARNING: cannot write " << aFile << endl;
        return;
    }
    fprintf(out, "# Q^2 test of the m_T spectra (0-10%%, 5 rapidity slices) of pi-, pi+ and protons, as in drawQ2result_j.cc:\n"
                 "# Q = sqrt(sum ((model - data) / data)^2 / N) over the bins of the data (pionsNeg2.root, pionsPos2.root,\n"
                 "# protons3.root) with data and model positive; model normalised as in compareSetups.cc (per event, unit\n"
                 "# rapidity and m_T - m_0, weight 1/m_T^2; without the scale factor of figure_distmt2.C).\n"
                 "# pions from m_T - m_0 = 400 MeV (Q_400) or from 0 (Q_0); protons always from 0. R: final radius of the SR\n"
                 "# model from the log of one job (-1: no log).\n");
    fprintf(out, "# %-34s %-11s %6s %8s %7s %5s %7s %5s %7s %7s %7s %7s %7s  %s\n", "production", "set", "R[fm]",
            "events", "Q_400", "N_400", "Q_0", "N_0", "pi-_400", "pi+_400", "pi-_0", "pi+_0", "p", "directory");
    for (size_t s = 0; s < aHists.size(); ++s) {
        const SetupHists &h = aHists[s];
        QValue species[2][3]; // [pions from 400, from 0][pi-, pi+, p]
        for (int v = 0; v < 2; ++v) {
            for (int j = 0; j < _N_RAP_; ++j) {
                for (int k = 0; k < 3; ++k) {
                    TH1 *model = k < 2 ? (TH1 *) h.mt[k][j] : (TH1 *) h.mtProton[j];
                    species[v][k].add(testQ2(data[k][j], model, k < 2 && v == 0 ? 400. : 0.));
                }
            }
        }
        QValue total[2];
        for (int v = 0; v < 2; ++v) {
            for (int k = 0; k < 3; ++k) total[v].add(species[v][k]);
        }
        fprintf(out, "  %-34s %-11s %6.3f %8d %7.4f %5d %7.4f %5d %7.4f %7.4f %7.4f %7.4f %7.4f  %s\n", aLabels[s].Data(),
                aSets[s].Data(), aRadii[s], h.events, total[0].q(), total[0].n, total[1].q(), total[1].n,
                species[0][0].q(), species[0][1].q(), species[1][0].q(), species[1][1].q(), species[0][2].q(),
                gSystem->BaseName(aDirs[s]));
    }
    fclose(out);
    cout << "Q^2 written to " << aFile << endl;
    for (TFile *f : expFile) delete f;
}

// ---------------------------------------------------------------------------------------------------------------------
// Figures

// One column of a figure: the curves of the productions (nullptr for a missing one), the data (TH1 or TGraph,
// may be nullptr) and the label of the column (rapidity range or centrality)
struct FigureStyle;
struct Column {
    std::vector<TH1D *> curves;
    TObject *data;
    TString label;
    const FigureStyle *style = nullptr; // own layout (x axis, ranges), else that of the figure
};

// Layout of a figure: axis titles and range, upper limit of the upper panels relative to the highest curve or point,
// positions (NDC of the pad) of the labels
struct FigureStyle {
    TString xtitle, ytitle, particle;
    double xmin, xmax;
    double headroom;
    bool ratioLayout; // labels as in make_ratio_figure (column label and particle on the right), else as in make_figure
    TString note = ""; // in the first column, if not empty (only with the data)
    int rows = 1; // the columns in this number of rows (drawColumn of testDistmt.cc)
    bool panelLabels = false; // (a), (b), ... above the columns (a setting of the figure, not of a column)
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
// of the interpolation is empty or the error of the interpolated production exceeds 50% are left out
// (interpolateModel of figure_distmt2.C).
TGraphErrors *dataRatioGraph(const std::vector<DataPoint> &points, TH1D *h)
{
    TGraphErrors *g = new TGraphErrors();
    for (const DataPoint &p : points) {
        double m, em;
        if (!interpolateModel(h, p.x, m, em)) continue;
        const double r = p.y / m;
        const int n = g->GetN();
        g->SetPoint(n, p.x, r);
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
    const FigureStyle &figureStyle = style;
    const int nx = columns.size();
    const int np = present.size();

    // Common range of the upper panels of the columns of the same layout, from the bins and points with statistical
    // errors below 25%: from 0 to above the highest curve or data point. The lower panels have the same range in all
    // figures, that of figure_distmt2.C (kRatioMin, kRatioMax).
    auto styleOf = [&](const Column &col) -> const FigureStyle & { return col.style ? *col.style : style; };
    const double maxError = 0.25;
    std::map<const FigureStyle *, double> ymaxOf, ymaxAnyOf; // ymaxAnyOf: of all bins, if none is precise enough
    std::vector<std::vector<TGraphErrors *>> ratios(nx);
    for (int ix = 0; ix < nx; ++ix) {
        const Column &col = columns[ix];
        const FigureStyle &cs = styleOf(col);
        double &ymax = ymaxOf[&cs], &ymaxAny = ymaxAnyOf[&cs];
        for (int s : present) {
            TH1D *h = col.curves[s];
            for (int i = h->FindBin(cs.xmin + 1e-9); i <= h->FindBin(cs.xmax - 1e-9); ++i) {
                if (h->GetBinError(i) <= maxError * h->GetBinContent(i)) ymax = TMath::Max(ymax, h->GetBinContent(i));
                ymaxAny = TMath::Max(ymaxAny, h->GetBinContent(i));
            }
        }
        if (auto *hd = dynamic_cast<TH1 *>(col.data)) ymax = TMath::Max(ymax, maxWithError(hd));
        if (auto *gd = dynamic_cast<TGraph *>(col.data)) ymax = TMath::Max(ymax, maxWithError(gd));
        ratios[ix].assign(comparison.setups.size(), nullptr);
        if (col.data == nullptr) continue;
        const std::vector<DataPoint> points = dataPoints(col.data, cs.xmin, cs.xmax);
        for (int s : present) ratios[ix][s] = dataRatioGraph(points, col.curves[s]);
    }
    for (auto &[cs, ymax] : ymaxOf) {
        if (ymax <= 0) ymax = ymaxAnyOf[cs];
    }

    // Without the lower panels the upper pad fills a lower canvas: kUpHeight is the height of the upper pad of
    // decorate_twopanels in pixels (fraction 0.62625 of 500), kHeightAlone the height of the canvas without the lower
    // panels. Text sizes, relative to the pad height, are scaled by textScale, and the vertical positions (NDC of the
    // pad) are mapped by yPos so that they keep their place relative to the frame.
    const double kUpHeight = 500 * 0.62625, kHeightAlone = 380;
    const double kTopMargin = 0.074, kTopAlone = kTopMargin * kUpHeight / kHeightAlone;
    const double kBottomAlone = 1 - kTopAlone - (1 - kTopMargin) * kUpHeight / kHeightAlone;
    const double textScale = aWithRatio ? 1. : kUpHeight / kHeightAlone;
    auto yPos = [&](double y) { return aWithRatio ? y : kBottomAlone + y * textScale; };

    // Each column 375 pixels wide: the frame of the upper panel has the same aspect ratio in all figures (with the
    // lower panels and without, where the frame keeps its height in pixels)
    const int ny = aWithRatio ? style.rows : 1, perRow = (nx + ny - 1) / ny;
    TCanvas *c = new TCanvas(Form("compare_%s_%s", comparison.name.Data(), gSystem->BaseName(fileName)), "", 0, 0,
                             375 * perRow, aWithRatio ? 500 * ny : kHeightAlone);
    for (int ix = 0; ix < nx; ++ix) {
        const Column &col = columns[ix];
        const FigureStyle &style = styleOf(col); // (hides the style of the figure)
        const double ymax = ymaxOf[&style];
        TH1D *first = col.curves[present[0]];
        // Primer of the lower panel with the binning of the curves (decorate_twopanels transfers the x range in bins)
        TH2F *primer = new TH2F(Form("%s_primer_%s", first->GetName(), comparison.name.Data()), "", first->GetNbinsX(),
                                first->GetXaxis()->GetXmin(), first->GetXaxis()->GetXmax(), 100, kRatioMin, kRatioMax);
        first->GetXaxis()->SetRangeUser(style.xmin, style.xmax);
        primer->GetXaxis()->SetRangeUser(style.xmin, style.xmax);
        vector<TVirtualPad *> pads = decorate_twopanels(first, primer, "hist c", style.xtitle, style.ytitle,
                                                        "HADES / model", false, 1, 0, 1001,
                                                        -1e8, -1e8, 0.1); // margins as in figure_distmt2
        overlapPads(pads, first);
        primer->GetYaxis()->SetNdivisions(505);
        if (nx == 1 || &style != &figureStyle) { // fewer labels on the x axis, which is as narrow as a column of
                                                  // several (also in a column with its own axis: the rapidity)
            first->GetXaxis()->SetNdivisions(505);
            primer->GetXaxis()->SetNdivisions(505);
        }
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
            setCurveStyle(h, s);
            if (h != first) h->Draw("hist c same");
        }
        if (col.data != nullptr) {
            if (auto *hd = dynamic_cast<TH1 *>(col.data)) hd->SetMarkerStyle(8);
            if (auto *gd = dynamic_cast<TGraph *>(col.data)) gd->SetMarkerStyle(8);
            col.data->Draw("p same");
        }
        // Legend in the second column (in the first one if it is the only one), from legendTop down
        const bool legendColumn = ix == TMath::Min(1, nx - 1);
        const int nLegend = present.size() + (col.data != nullptr ? 1 : 0);
        const double legendTop = nx > 1 ? 0.84 : 0.83, legendBottom = legendTop - 0.055 * nLegend;
        // in a column of several, a long legend would run into the particle, which is then left out there (it is in
        // the other columns)
        if (!(legendColumn && nx > 1 && legendBottom < 0.6)) {
            setOPT_text2(style.particle.Data(), style.ratioLayout ? 0.7 : 0.8, yPos(0.4761821), 0.9, yPos(0.656007),
                         kBlack, 0.1 * textScale);
        }
        // Range of the column at the top: with several columns of ratios on the right, aligned with the right edge of
        // the frame (the legend is on the left); in a single column on the left, the parameters on the right
        if (style.ratioLayout && nx > 1) {
            setOPT_text2(col.label.Data(), 0.5, yPos(0.85), 0.9, yPos(0.95), 9, 0.039 * textScale)->SetTextAlign(33);
        } else {
            setOPT_text2(col.label.Data(), 0.25, yPos(0.85), 0.45, yPos(0.95), 9, 0.039 * textScale);
        }
        // Parameters in the first column, legend in the second one (in the first one, below the parameters, if it is
        // the only one)
        // note in the first column: in the upper left corner with several columns of ratios, else on the right below
        // the particle, above the tail of the spectra (the legend may reach the middle of the frame)
        if (ix == 0 && style.note != "" && col.data != nullptr) {
            if (style.ratioLayout && nx > 1) {
                setOPT_text2(style.note, 0.25, yPos(0.85), 0.45, yPos(0.95), kBlack, 0.035 * textScale)->SetTextAlign(13);
            } else {
                setOPT_text2(style.note, 0.5, yPos(0.33), 0.9, yPos(0.43), kBlack, 0.035 * textScale)->SetTextAlign(33);
            }
        }
        if (ix == 0) {
            if (nx > 1) {
                setOPT_text2(strParam, 0.6, yPos(0.6), 0.7, yPos(0.7), kBlack, 0.035 * textScale);
            } else {
                setOPT_text2(strParam, 0.55, yPos(0.85), 0.9, yPos(0.95), kBlack, 0.035 * textScale);
            }
        }
        if (legendColumn) {
            // further left with long labels (as those with the parameters), which would otherwise leave the frame, at
            // the left edge with the longest ones (temperature, radius and more); the length as printed, without the
            // TLatex commands
            int maxLength = 0;
            for (int s : present) {
                TString printed = comparison.setups[s].label;
                printed.ReplaceAll("#it{", "").ReplaceAll("#times", "x").ReplaceAll("{", "").ReplaceAll("}", "");
                maxLength = TMath::Max(maxLength, printed.Length());
            }
            const double x1 = nx > 1 ? (maxLength > 28 ? 0.25 : maxLength > 22 ? 0.42 : 0.5) : 0.25;
            TLegend *legend = new TLegend(x1, yPos(legendBottom), x1 + 0.35, yPos(legendTop), "", "brNDC");
            legend->SetBorderSize(0);
            legend->SetFillStyle(0);
            legend->SetTextFont(42);
            legend->SetTextSize(0.035 * textScale);
            for (int s : present) {
                legend->AddEntry(col.curves[s], comparison.setups[s].label, "l");
            }
            if (col.data != nullptr) legend->AddEntry(col.data, "HADES", "p");
            legend->Draw();
        }

        solidLine(style.xmin, style.xmax, 0);

        if (!aWithRatio) {
            c->cd();
            pads[1]->SetPad(1.0 * ix / nx, 0, 1.0 * (ix + 1) / nx, 1);
            pads[1]->Draw();
            continue;
        }

        pads[2]->cd();
        TLine *one = new TLine(style.xmin, 1, style.xmax, 1); // solid: not taken for a production
        one->SetLineColor(kGray + 2);
        one->Draw();
        // Ratios as lines in the colour and dash pattern of the productions, without the errors (a single point as an x)
        for (int s : present) {
            TGraphErrors *g = ratios[ix][s];
            if (g == nullptr || g->GetN() == 0) continue;
            const Int_t color = curveColor(s);
            g->SetLineColor(color);
            g->SetLineStyle(curveLineStyle(s));
            g->SetLineWidth(LINE_WIDTH);
            g->SetMarkerStyle(5);
            g->SetMarkerSize(kCurveMarkerSize);
            g->SetMarkerColor(color);
            g->Draw(g->GetN() == 1 ? "px same" : "lx same");
        }
        solidLine(style.xmin, style.xmax, kRatioMin);

        c->cd(); // drawColumn draws the pads into the current pad
        drawColumn(pads[1], pads[2], ix, nx, ny);
        if (figureStyle.panelLabels) drawPanelLabel(c, pads[1], ix);
    }
    saveFigure(c, fileName);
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

    // with parameter sets fixed for the productions the figures join different sets: not in a directory of a set
    const bool fixedSets = !comparison.setups[comparison.reference].set.IsNull();
    const TString outDir = fixedSets ? TString(Form("%s/%s", kCompareOut.Data(), comparison.name.Data()))
                                     : TString(Form("%s/%s/%s", kCompareOut.Data(), comparison.name.Data(), set.Data()));
    RootUtils::checkAndCreateDir(outDir.Data());

    // Labels with the final radius of the SR model
    Comparison shown = comparison;
    std::vector<double> radii(comparison.setups.size(), -1);
    if (comparison.radiusInLabels || comparison.q2) {
        for (int s : present) {
            const Setup &setup = comparison.setups[s];
            radii[s] = finalRadius(setup.dir, setup.set.IsNull() ? set : setup.set);
            if (comparison.radiusInLabels && radii[s] > 0) {
                shown.setups[s].label += Form(", #it{R} = %.2f fm", radii[s]);
            }
        }
    }
    // Q^2 test of the m_T spectra, for the productions drawn and those of q2Only
    if (comparison.q2) {
        auto plain = [](TString label) { return label.ReplaceAll("#it{", "").ReplaceAll("}", "").ReplaceAll("#", ""); };
        std::vector<TString> labels, sets, dirs;
        std::vector<double> qRadii;
        std::vector<SetupHists> qHists;
        for (int s : present) {
            const Setup &setup = comparison.setups[s];
            labels.push_back(plain(setup.label));
            sets.push_back(setup.set.IsNull() ? set : setup.set);
            dirs.push_back(setup.dir);
            qRadii.push_back(radii[s]);
            qHists.push_back(hists[s]);
        }
        for (size_t e = 0; e < comparison.q2Only.size(); ++e) {
            const Setup &extra = comparison.q2Only[e];
            const TString extraSet = extra.set.IsNull() ? set : extra.set;
            const std::map<TString, int> extraSets = setsOf(extra.dir);
            if (!extraSets.count(extraSet)) {
                cout << "WARNING: " << comparison.name << ", " << extraSet << ": no events in " << extra.dir << ", \""
                     << extra.label << "\" left out of Q^2" << endl;
                continue;
            }
            SetupHists h = setupHists(extra.dir, extraSet, extraSets.at(extraSet),
                                      Form("%s_%s_q2only%zu", comparison.name.Data(), set.Data(), e));
            if (h.events <= 0) continue;
            labels.push_back(plain(extra.label));
            sets.push_back(extraSet);
            dirs.push_back(extra.dir);
            qRadii.push_back(finalRadius(extra.dir, extraSet));
            qHists.push_back(h);
        }
        writeQ2(outDir + "/Q2_mt.txt", labels, sets, qRadii, qHists, dirs);
    }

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
                          partNames[k], PtMin, PtMaxDraw, 1.25, false};
        // only mid-rapidity (the middle slice in the order of increasing y): the only p_T spectra published by HADES
        // (more room above the curves: in a single column the legend is above the peak of the spectra, here with one
        // more entry for the data)
        // The productions are scaled to the data (ptScaleFactor of figure_distmt2.C; copies: the spectra are
        // kept for the other comparisons and drawn unscaled without the data)
        Column mid = columns[_N_RAP_ / 2];
        Column midScaled = mid;
        for (int s : present) {
            TH1D *h = (TH1D *) mid.curves[s]->Clone(TString(mid.curves[s]->GetName()) + "_scaled");
            const double factor = ptScaleFactor(h, (TH1 *) mid.data);
            h->Scale(factor);
            if (mid.data != nullptr) {
                cout << "p_T of " << kPionTxt[k] << ", " << comparison.name << ", " << set << ", "
                     << comparison.setups[s].label << ": scaled by " << factor << endl;
            }
            midScaled.curves[s] = h;
        }
        FigureStyle styleMid = style;
        styleMid.headroom = 2.2;
        styleMid.note = kPtNormText;
        drawComparisonFigure(shown, present, {midScaled}, styleMid, strParam,
                             outDir + "/pid" + kPionTxt[k] + "_pt_midrap.png");
        // and without the data and the lower panel, unscaled
        mid.data = nullptr;
        styleMid.headroom = 1.9;
        drawComparisonFigure(shown, present, {mid}, styleMid, strParam,
                             outDir + "/pid" + kPionTxt[k] + "_pt_midrap_nodata.png", false);
    }

    // Ratio pi-/pi+ of the rapidity distributions, alone and as the last panel of the figure of the m_T spectra
    Column colRap{std::vector<TH1D *>(nSetups, nullptr),
                  expPionRatioRap(expFileRap, Form("exp_rap_ratio_%s_%s", comparison.name.Data(), set.Data())), expCentralityRap};
    for (int s : present) {
        TH1D *h = (TH1D *) hists[s].rap[0]->Clone(TString(hists[s].rap[0]->GetName()) + "_ratio");
        h->Divide(hists[s].rap[1]);
        colRap.curves[s] = h;
    }
    const FigureStyle styleRap{"#it{y}_{cm}", pionRatioName, pionRatioName, YMinRatio, YMaxRatio, 2.4, true};

    // Ratio pi-/pi+ of the m_T spectra, one column per rapidity slice, and that of the rapidity distributions; with
    // the labels (a), (b), ...
    {
        std::vector<Column> columns;
        for (int j : rapOrder) {
            Column col{std::vector<TH1D *>(nSetups, nullptr),
                       expPionRatio(expFilePiM, expFilePiP, graphName[j], Form("exp_mt_ratio_%s_%s_%s", comparison.name.Data(), set.Data(), rapRange[j].Data())),
                       rapName[j]};
            // the productions scaled to the data at kPionRatioNormMin-Max (figure_distmt2.C), to compare the shapes
            for (int s : present) {
                TH1D *h = (TH1D *) hists[s].mt[0][j]->Clone(TString(hists[s].mt[0][j]->GetName()) + "_ratio");
                h->Divide(hists[s].mt[1][j]);
                const double factor = scaleToExpRatio(h, (TH1 *) col.data);
                if (col.data != nullptr) {
                    cout << "pi-/pi+ of m_T, " << comparison.name << ", " << set << ", " << rapRange[j] << ", "
                         << comparison.setups[s].label << ": scaled by " << factor << endl;
                }
                col.curves[s] = h;
            }
            columns.push_back(col);
        }
        Column rap = colRap;
        rap.style = &styleRap;
        columns.push_back(rap);
        FigureStyle style{"#it{m}_{T}#minus#it{m}_{0} [MeV/#it{c^{2}}]", pionRatioName, pionRatioName, XMin, XMaxRatio, 1.3, true,
                          kPionRatioNormText, figureRows(columns.size()), true};
        drawComparisonFigure(shown, present, columns, style, strParam,
                             outDir + "/pid" + subfigureTxt(kPionRatio) + "_mt_rapslices.png");
    }

    // The ratio of the rapidity distributions alone, with the data and the lower panel and without them
    drawComparisonFigure(shown, present, {colRap}, styleRap, strParam, outDir + "/pid" + subfigureTxt(kPionRatio) + "_y.png");
    colRap.data = nullptr;
    drawComparisonFigure(shown, present, {colRap}, styleRap, strParam,
                         outDir + "/pid" + subfigureTxt(kPionRatio) + "_y_nodata.png", false);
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
