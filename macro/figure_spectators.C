// Positions of the spectator nucleons at their initialization (CoulombAfterburner::AddSpectators) in one event of
// an event file: 3D scatter plot, protons and neutrons in different colors, nucleus A (moving in +z) with full and
// nucleus B (moving in -z) with open markers. The beam axis z is drawn horizontally (the first axis of the frame),
// y vertically.
//
// Run from macro/:
//   root -l -b -q 'figure_spectators.C("event000.root")'
//   root -l -b -q 'figure_spectators.C("event000.root", 0, 10, 30, "spectators.png")'
// aEvent: index of the event in the file (0 = first); aTheta, aPhi: view angles in degrees (TPad::SetTheta/SetPhi);
// positions are in fm, as stored in the event files.

#include <iostream>
#include <vector>
#include <TFile.h>
#include <TTree.h>
#include <TH3F.h>
#include <TCanvas.h>
#include <TPolyMarker3D.h>
#include <TLegend.h>
#include <TLatex.h>
#include <TMath.h>
#include <TStyle.h>
#include "./../build/include/ParticleCoor.h"

using namespace std;

// Spectators get the PDG codes of protons and neutrons + 70000, positive in nucleus A, negative in nucleus B
static const Int_t kSpectatorProton  = 72212;
static const Int_t kSpectatorNeutron = 72112;

// Sizes and font as in drawStyle.C (HistogramTemplate), used by the other figures
static const Float_t kTitleSize = 0.06;
static const Float_t kLabelSize = 0.05;
static const Int_t   kFont      = 42;

// Number of points set with SetNextPoint (GetN() is the size of the allocated array)
Int_t NPoints(TPolyMarker3D *aPM) { return aPM->GetLastPoint() + 1; }

void figure_spectators(TString aFileName = "event000.root", Int_t aEvent = 0, Double_t aTheta = 10, Double_t aPhi = 30,
                       TString aOutName = "spectators.png", Double_t aMarkerSize = 2.5)
{
    gStyle->SetOptStat(0);
    gStyle->SetOptTitle(0);

    TFile *tFile = TFile::Open(aFileName, "READ");
    if (!tFile || tFile->IsZombie()) {
        cerr << "Cannot open " << aFileName << endl;
        return;
    }
    TTree *tTree = (TTree *) tFile->Get(_PARTICLES_TREE_);
    if (!tTree) {
        cerr << "No tree " << _PARTICLES_TREE_ << " in " << aFileName << endl;
        return;
    }
    StructParticle tParticle;
    tTree->SetBranchAddress(_PARTICLE_BRANCH_, &tParticle);

    // Groups: proton A, neutron A, proton B, neutron B
    const Int_t    tPid[4]    = {kSpectatorProton, kSpectatorNeutron, -kSpectatorProton, -kSpectatorNeutron};
    const char    *tLabel[4]  = {"protons A", "neutrons A", "protons B", "neutrons B"};
    const Int_t    tColor[4]  = {kRed+1, kAzure+2, kRed+1, kAzure+2};
    const Int_t    tStyle[4]  = {20, 20, 24, 24};
    vector<TPolyMarker3D *> tMarkers;
    for (Int_t i = 0; i < 4; ++i) {
        TPolyMarker3D *tPM = new TPolyMarker3D();
        tPM->SetMarkerColor(tColor[i]);
        tPM->SetMarkerStyle(tStyle[i]);
        tPM->SetMarkerSize(aMarkerSize);
        tMarkers.push_back(tPM);
    }

    // Particles of one event are consecutive in the tree
    Int_t    tEventIndex = -1;
    UInt_t   tEventId = 0;      // of the current entry
    UInt_t   tShownEventId = 0; // of the event shown
    Float_t  tTime = 0;
    Double_t tMaxCoor = 0;
    Int_t    tNspec = 0;
    for (Long64_t iEntry = 0; iEntry < tTree->GetEntries(); ++iEntry) {
        tTree->GetEntry(iEntry);
        if (iEntry == 0 || tParticle.eventid != tEventId) {
            tEventId = tParticle.eventid;
            ++tEventIndex;
        }
        if (tEventIndex < aEvent) continue;
        if (tEventIndex > aEvent) break;
        tShownEventId = tEventId;
        for (Int_t i = 0; i < 4; ++i) {
            if (tParticle.pid != tPid[i]) continue;
            tMarkers[i]->SetNextPoint(tParticle.z, tParticle.x, tParticle.y); // frame axes: z, x, y
            tMaxCoor = TMath::Max(tMaxCoor, (Double_t) TMath::Max(TMath::Abs(tParticle.x),
                                  TMath::Max(TMath::Abs(tParticle.y), TMath::Abs(tParticle.z))));
            tTime = tParticle.t;
            ++tNspec;
        }
    }
    if (tEventIndex < aEvent) {
        cerr << aFileName << " has only " << tEventIndex + 1 << " events" << endl;
        return;
    }
    cout << "Event " << aEvent << " (eventid " << tShownEventId << "): " << tNspec << " spectators";
    for (Int_t i = 0; i < 4; ++i) cout << ", " << NPoints(tMarkers[i]) << " " << tLabel[i];
    cout << endl;
    if (tNspec == 0) {
        cerr << "No spectators in event " << aEvent << " (Coulomb afterburner with spectators not used?)" << endl;
        return;
    }

    // The same range on all axes, so that the shape of the nuclei is not distorted
    Double_t tRange = TMath::Ceil((tMaxCoor + 1.0) / 5.0) * 5.0;

    TCanvas *tCanvas = new TCanvas("cSpectators", "", 0, 0, 800, 800);
    tCanvas->SetMargin(0.2, 0.05, 0.12, 0.15);
    tCanvas->SetTheta(aTheta);
    tCanvas->SetPhi(aPhi);
    TH3F *tFrame = new TH3F("hSpectatorsFrame", "", 1, -tRange, tRange, 1, -tRange, tRange, 1, -tRange, tRange);
    tFrame->GetXaxis()->SetTitle("z (fm)");
    tFrame->GetYaxis()->SetTitle("x (fm)");
    tFrame->GetZaxis()->SetTitle("y (fm)");
    for (TAxis *tAxis : {tFrame->GetXaxis(), tFrame->GetYaxis(), tFrame->GetZaxis()}) {
        tAxis->SetTitleFont(kFont);
        tAxis->SetLabelFont(kFont);
        tAxis->SetTitleSize(kTitleSize);
        tAxis->SetLabelSize(kLabelSize);
        tAxis->SetTitleOffset(1.3);
        tAxis->SetNdivisions(505);
        tAxis->CenterTitle();
    }
    tFrame->GetZaxis()->SetTitleOffset(0.8);
    tFrame->Draw("BOX");
    for (TPolyMarker3D *tPM : tMarkers) {
        if (NPoints(tPM) > 0) tPM->Draw();
    }

    TLegend *tLegend = new TLegend(0.03, 0.87, 0.63, 0.98, "", "brNDC");
    tLegend->SetNColumns(2);
    tLegend->SetBorderSize(0);
    tLegend->SetFillStyle(0);
    tLegend->SetTextFont(kFont);
    tLegend->SetTextSize(0.035);
    for (Int_t i = 0; i < 4; ++i) {
        if (NPoints(tMarkers[i]) > 0) {
            tLegend->AddEntry(tMarkers[i], Form("%s (%i)", tLabel[i], NPoints(tMarkers[i])), "p");
        }
    }
    tLegend->Draw();

    TLatex tText;
    tText.SetNDC();
    tText.SetTextFont(kFont);
    tText.SetTextSize(0.035);
    tText.SetTextAlign(31);
    tText.DrawLatex(0.97, 0.95, Form("event %i, t = %.1f fm/#it{c}", aEvent, tTime));

    tCanvas->Modified();
    tCanvas->Update();
    tCanvas->SaveAs(aOutName);
}
