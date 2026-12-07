// Dependence of the number of participants on the impact parameter as used by the Coulomb afterburner to place the
// spectators (CoulombAfterburner::SampleImpB), from one file.
//
// The afterburner fills a table N_part vs b from 10000 Glauber MC events (TGlauberMC, Au+Au) at the first event of a
// job. For each event, N_part is estimated from the total charge of the primary particles (x 197/79), and b is drawn
// from the projection of the table at this N_part. The input can be:
// - controlHists.root of a job, or of a parameter set merged by mergeJobOutput.py (the tables of the jobs added up):
//   the table itself, hNpartImpB (b in fm, 100 bins 0-20 fm; N_part, 400 bins 0-400);
// - an event file without the table (older versions): each projection used is written there as hNpartImpB_<N_part>.
//   The table is put together from them in the rows of N_part that occurred in the events of the file (except the
//   first event: its projection is made before the event file is opened).
// The figure shows the table and the mean b with its RMS, per N_part (projections) or in groups of N_part (table).
//
// Run from macro/:
//   root -l -b -q 'figure_npartimpb.C("controlHists.root")'
//   root -l -b -q 'figure_npartimpb.C("event000.root", "npartimpb.png")'

#include <iostream>
#include <map>
#include <TFile.h>
#include <TKey.h>
#include <TH1D.h>
#include <TH2D.h>
#include <TGraphErrors.h>
#include <TCanvas.h>
#include <TLegend.h>
#include <TLatex.h>
#include <TMath.h>
#include <TStyle.h>

using namespace std;

// Sizes and font as in drawStyle.C (HistogramTemplate), used by the other figures
static const Float_t kTitleSize = 0.06;
static const Float_t kLabelSize = 0.05;
static const Int_t   kFont      = 42;

// Name of the table in controlHists.root, and prefix of its projections in the event files
static const TString kTableName = "hNpartImpB";

// Table put together from the projections hNpartImpB_<N_part> in aFile, with the binning of the afterburner's table
// (N_part in bins of 1, N_part in [N_part, N_part + 1)); nullptr if there are none
TH2D *TableFromProjections(TFile *aFile, Int_t &aNProjs)
{
    const TString tPrefix = kTableName + "_";
    map<Int_t, TH1D *> tProjs;
    TIter tNext(aFile->GetListOfKeys());
    while (TKey *tKey = (TKey *) tNext()) {
        TString tName = tKey->GetName();
        if (!tName.BeginsWith(tPrefix)) continue;
        TString tNpartStr = tName(tPrefix.Length(), tName.Length());
        if (!tNpartStr.IsDigit()) continue;
        TH1D *tProj = dynamic_cast<TH1D *>(tKey->ReadObj());
        if (!tProj) continue;
        tProj->SetDirectory(nullptr);
        tProjs[tNpartStr.Atoi()] = tProj;
    }
    aNProjs = tProjs.size();
    if (tProjs.empty()) return nullptr;

    TAxis *tBAxis = tProjs.begin()->second->GetXaxis();
    TH2D *hTable = new TH2D("hNpartImpBTable", "", tBAxis->GetNbins(), tBAxis->GetXmin(), tBAxis->GetXmax(),
                            400, 0, 400);
    for (auto &[tNpart, tProj] : tProjs) {
        for (Int_t iBin = 1; iBin <= tProj->GetNbinsX(); ++iBin) {
            Double_t tContent = tProj->GetBinContent(iBin);
            if (tContent > 0) hTable->Fill(tProj->GetBinCenter(iBin), tNpart, tContent);
        }
    }
    return hTable;
}

void figure_npartimpb(TString aFileName = "controlHists.root", TString aOutName = "npartimpb.png")
{
    gStyle->SetOptStat(0);
    gStyle->SetOptTitle(0);

    TFile *tFile = TFile::Open(aFileName, "READ");
    if (!tFile || tFile->IsZombie()) {
        cerr << "Cannot open " << aFileName << endl;
        return;
    }

    // The table if it is in the file, otherwise put together from the projections
    TH2D *hTable = nullptr;
    Int_t tNProjs = 0;
    Bool_t tFullTable = kFALSE;
    if (TH2 *tSaved = dynamic_cast<TH2 *>(tFile->Get(kTableName))) {
        hTable = new TH2D();
        tSaved->Copy(*hTable);
        hTable->SetName("hNpartImpBTable");
        hTable->SetDirectory(nullptr);
        tFullTable = kTRUE;
    } else {
        hTable = TableFromProjections(tFile, tNProjs);
    }
    if (!hTable) {
        cerr << "Neither " << kTableName << " nor " << kTableName << "_* in " << aFileName
             << " (Coulomb afterburner with spectators not used?)" << endl;
        return;
    }
    Double_t tEntries = hTable->Integral();

    // Mean b and its RMS per group of N_part bins: the table has enough entries for groups of 10
    const Int_t tGroup = tFullTable ? 10 : 1;
    TGraphErrors *gMean = new TGraphErrors();
    Int_t tFirstRow = 0, tLastRow = 0, tLastBCol = 0;
    for (Int_t iRow = 1; iRow <= hTable->GetNbinsY(); iRow += tGroup) {
        Int_t iRowUp = TMath::Min(iRow + tGroup - 1, hTable->GetNbinsY());
        TH1D *tProj = hTable->ProjectionX("hNpartImpBProj", iRow, iRowUp);
        if (tProj->Integral() > 0) {
            // N_part is an integer: the low edge of its bin; mean over the rows of the group
            Double_t tSumW = 0, tSumNpart = 0;
            for (Int_t jRow = iRow; jRow <= iRowUp; ++jRow) {
                Double_t tW = hTable->Integral(1, hTable->GetNbinsX(), jRow, jRow);
                if (tW <= 0) continue;
                tSumW += tW;
                tSumNpart += tW * hTable->GetYaxis()->GetBinLowEdge(jRow);
                if (tFirstRow == 0) tFirstRow = jRow;
                tLastRow = jRow;
            }
            Int_t iPoint = gMean->GetN();
            gMean->SetPoint(iPoint, tProj->GetMean(), tSumNpart / tSumW);
            gMean->SetPointError(iPoint, tProj->GetRMS(), 0);
            tLastBCol = TMath::Max(tLastBCol, tProj->FindLastBinAbove(0));
        }
        delete tProj;
    }
    Double_t tNpartMin = hTable->GetYaxis()->GetBinLowEdge(tFirstRow);
    Double_t tNpartMax = hTable->GetYaxis()->GetBinLowEdge(tLastRow);
    cout << aFileName << ": " << (tFullTable ? "table " + kTableName : Form("%i projections", tNProjs))
         << ", N_part from " << tNpartMin << " to " << tNpartMax << ", " << tEntries << " Glauber MC events" << endl;

    TCanvas *tCanvas = new TCanvas("cNpartImpB", "", 0, 0, 850, 700);
    tCanvas->SetMargin(0.17, 0.2, 0.13, 0.06);
    tCanvas->SetTickx();
    tCanvas->SetTicky();
    hTable->GetXaxis()->SetRangeUser(0, TMath::Ceil(hTable->GetXaxis()->GetBinUpEdge(tLastBCol) + 1));
    hTable->GetYaxis()->SetRangeUser(TMath::Max(0.0, TMath::Floor((tNpartMin - 20) / 50.0) * 50),
                                     TMath::Min(400.0, TMath::Ceil((tNpartMax + 20) / 50.0) * 50));
    hTable->GetXaxis()->SetTitle("#it{b} (fm)");
    hTable->GetYaxis()->SetTitle("#it{N}_{part}");
    hTable->GetZaxis()->SetTitle("Glauber MC events");
    for (TAxis *tAxis : {hTable->GetXaxis(), hTable->GetYaxis(), hTable->GetZaxis()}) {
        tAxis->SetTitleFont(kFont);
        tAxis->SetLabelFont(kFont);
        tAxis->SetTitleSize(kTitleSize);
        tAxis->SetLabelSize(kLabelSize);
    }
    hTable->GetXaxis()->SetTitleOffset(0.9);
    hTable->GetYaxis()->SetTitleOffset(1.3);
    hTable->GetZaxis()->SetTitleOffset(1.1);
    hTable->Draw("COLZ");

    gMean->SetMarkerStyle(20);
    gMean->SetMarkerSize(0.8);
    gMean->SetMarkerColor(kBlack);
    gMean->SetLineColor(kBlack);
    gMean->Draw("P same");

    TLegend *tLegend = new TLegend(0.36, 0.82, 0.78, 0.92, "", "brNDC");
    tLegend->SetBorderSize(0);
    tLegend->SetFillStyle(0);
    tLegend->SetTextFont(kFont);
    tLegend->SetTextSize(0.035);
    tLegend->AddEntry(gMean, tFullTable ? Form("mean #it{b} #pm RMS, #Delta#it{N}_{part} = %i", tGroup)
                                        : "mean #it{b} #pm RMS", "lp");
    tLegend->Draw();

    TLatex tText;
    tText.SetNDC();
    tText.SetTextFont(kFont);
    tText.SetTextSize(0.035);
    if (tFullTable) {
        tText.DrawLatex(0.38, 0.77, Form("Glauber MC table, %.0f events", tEntries));
    } else {
        tText.DrawLatex(0.20, 0.17, Form("%i values of #it{N}_{part}, %.0f Glauber MC events", tNProjs, tEntries));
    }

    tCanvas->SaveAs(aOutName);
}
