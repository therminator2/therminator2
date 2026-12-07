// Dependence of the number of participants on the impact parameter as used by the Coulomb afterburner to place the
// spectators (CoulombAfterburner::SampleImpB), from one event file.
//
// The afterburner fills a table N_part vs b from 10000 Glauber MC events (TGlauberMC, Au+Au) at the first event of a
// job. For each event, N_part is estimated from the total charge of the primary particles (x 197/79), and b is drawn
// from the projection of the table at this N_part. The table itself is not saved, but each projection used is written
// to the event file as hNpartImpB_<N_part> (b in fm, 100 bins 0-20 fm). This macro puts them together: the table in
// the rows of N_part that occurred in the events of the file, and the mean b with the RMS for each of them.
//
// Run from macro/:
//   root -l -b -q 'figure_npartimpb.C("event000.root")'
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

void figure_npartimpb(TString aFileName = "event000.root", TString aOutName = "npartimpb.png")
{
    gStyle->SetOptStat(0);
    gStyle->SetOptTitle(0);

    TFile *tFile = TFile::Open(aFileName, "READ");
    if (!tFile || tFile->IsZombie()) {
        cerr << "Cannot open " << aFileName << endl;
        return;
    }

    // Projections of the table at the values of N_part, from the name hNpartImpB_<N_part>
    const TString tPrefix = "hNpartImpB_";
    map<Int_t, TH1D *> tProjs;
    TIter tNext(tFile->GetListOfKeys());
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
    if (tProjs.empty()) {
        cerr << "No histograms " << tPrefix << "* in " << aFileName
             << " (Coulomb afterburner with spectators not used?)" << endl;
        return;
    }

    // The table in the rows of N_part found, and the mean b and its RMS per N_part
    TAxis   *tBAxis = tProjs.begin()->second->GetXaxis();
    Int_t    tNpartMin = tProjs.begin()->first;
    Int_t    tNpartMax = tProjs.rbegin()->first;
    Int_t    tNpartLow = TMath::Max(0, (Int_t) (TMath::Floor((tNpartMin - 20) / 50.0) * 50));
    Int_t    tNpartUp  = TMath::Min(400, (Int_t) (TMath::Ceil((tNpartMax + 20) / 50.0) * 50));
    TH2D *hTable = new TH2D("hNpartImpBTable", "", tBAxis->GetNbins(), tBAxis->GetXmin(), tBAxis->GetXmax(),
                            tNpartUp - tNpartLow, tNpartLow, tNpartUp);
    TGraphErrors *gMean = new TGraphErrors();
    Double_t tEntries = 0, tBMax = 0;
    for (auto &[tNpart, tProj] : tProjs) {
        for (Int_t iBin = 1; iBin <= tProj->GetNbinsX(); ++iBin) {
            Double_t tContent = tProj->GetBinContent(iBin);
            if (tContent <= 0) continue;
            hTable->Fill(tProj->GetBinCenter(iBin), tNpart, tContent);
            tBMax = TMath::Max(tBMax, tProj->GetXaxis()->GetBinUpEdge(iBin));
        }
        tEntries += tProj->GetEntries();
        if (tProj->Integral() <= 0) continue;
        Int_t iPoint = gMean->GetN();
        gMean->SetPoint(iPoint, tProj->GetMean(), tNpart);
        gMean->SetPointError(iPoint, tProj->GetRMS(), 0);
    }
    cout << aFileName << ": " << tProjs.size() << " values of N_part from " << tNpartMin << " to " << tNpartMax
         << ", " << tEntries << " Glauber MC events in these rows of the table" << endl;

    TCanvas *tCanvas = new TCanvas("cNpartImpB", "", 0, 0, 850, 700);
    tCanvas->SetMargin(0.17, 0.2, 0.13, 0.06);
    tCanvas->SetTickx();
    tCanvas->SetTicky();
    hTable->GetXaxis()->SetRangeUser(0, TMath::Ceil(tBMax + 1));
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

    TLegend *tLegend = new TLegend(0.42, 0.80, 0.78, 0.92, "", "brNDC");
    tLegend->SetBorderSize(0);
    tLegend->SetFillStyle(0);
    tLegend->SetTextFont(kFont);
    tLegend->SetTextSize(0.04);
    tLegend->AddEntry(gMean, "mean #it{b} #pm RMS", "lp");
    tLegend->Draw();

    TLatex tText;
    tText.SetNDC();
    tText.SetTextFont(kFont);
    tText.SetTextSize(0.035);
    tText.DrawLatex(0.20, 0.17, Form("%i values of #it{N}_{part}, %.0f Glauber MC events", (Int_t) tProjs.size(),
                                     tEntries));

    tCanvas->SaveAs(aOutName);
}
