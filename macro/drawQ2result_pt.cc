#include <iostream>
#include "TString.h"
#include "TMath.h"
#include "TH2.h"
#include "TFile.h"
#include "TH1.h"
#include "TCanvas.h"
#include "TStyle.h"
#include "TSystem.h"

#include "StructParams.h"

using namespace std;

struct QValue
{
    double qVal;
    int   dof;
};

QValue append(QValue structure1,QValue structure2)
{
    structure1.qVal += structure2.qVal;
    structure1.dof += structure2.dof;

    return structure1;
}

QValue testQ2(TH1D *hExp, TH1D *hModel, bool isPi = false)
{
    if (hExp == nullptr || hModel == nullptr) {
        return QValue{0.0, 0};
    }
    const int NExp = hExp->GetEntries();
    double Q2 = 0;
    int goodBin = 0;
    QValue result;
    double binCenter = 0;
    
    for(int i = 0; i < NExp; i++)
    {
        double yExp, yModel;

        yExp = hExp->GetBinContent(i);
        binCenter = hExp->GetBinCenter(i);
       // yModel = hModel->Interpolate(binCenter);
        yModel = hModel->GetBinContent(hModel->FindBin(binCenter));

        if(yExp > 1.0e-20 && yModel > 1.0e-20 && !isPi)  //so it won't include empty bins and try dividing by 0;   !isPim: is not a pi
        {
            Q2 += (yModel*yModel - 2*yModel*yExp + yExp*yExp)/(yExp*yExp);
            goodBin++;
        }
        else if(yExp > 1.0e-20 && yModel > 1.0e-20/* && binCenter >= 50*/)
       // else if(yExp > 1.0e-20 && yModel > 1.0e-20 && binCenter >= 400)
        {
            Q2 += (yModel*yModel - 2*yModel*yExp + yExp*yExp)/(yExp*yExp);
            goodBin++;
        }
    }

    result.qVal = Q2;
    result.dof = goodBin;

    return result;
}

void drawQ2result_pt()
{
    gStyle->SetOptStat(0);
/*

    vector<StructParams> params{
        StructParams{ "H100", "E0", "D0", 0.0100, 0.0, 0.0, 0, 0},
        StructParams{ "H100", "E0", "D2", 0.0100, 0.0, 0.2, 1, 0},
        StructParams{ "H100", "E0", "D4", 0.0100, 0.0, 0.4, 2, 0},
        StructParams{ "H150", "E0", "D0", 0.0150, 0.0, 0.0, 0, 1},
        StructParams{ "H150", "E0", "D2", 0.0150, 0.0, 0.2, 1, 1},
        StructParams{ "H150", "E0", "D4", 0.0150, 0.0, 0.4, 2, 1},
        StructParams{ "H225", "E0", "D0", 0.0225, 0.0, 0.0, 0, 2},
        StructParams{ "H225", "E0", "D2", 0.0225, 0.0, 0.2, 1, 2},
        StructParams{ "H225", "E0", "D4", 0.0225, 0.0, 0.4, 2, 2},
        StructParams{ "H150", "E0", "D6", 0.0150, 0.0, 0.6, 3, 1},
        StructParams{ "H225", "E0", "D6", 0.0225, 0.0, 0.6, 3, 2},
        StructParams{ "H300", "E0", "D2", 0.0300, 0.0, 0.2, 1, 3},
        StructParams{ "H300", "E0", "D4", 0.0300, 0.0, 0.4, 2, 3},
        StructParams{ "H300", "E0", "D6", 0.0300, 0.0, 0.6, 3, 3},
        StructParams{ "H150", "E0", "D8", 0.0150, 0.0, 0.8, 4, 1},
        StructParams{ "H225", "E0", "D8", 0.0225, 0.0, 0.8, 4, 2},
        StructParams{ "H300", "E0", "D8", 0.0300, 0.0, 0.8, 4, 3},
        StructParams{ "H150", "E0", "D11", 0.0150, 0.0, 1.0, 5, 1},
        StructParams{ "H225", "E0", "D11", 0.0225, 0.0, 1.0, 5, 2},
        StructParams{ "H300", "E0", "D11", 0.0300, 0.0, 1.0, 5, 3},
        StructParams{ "H150", "E0", "D13", 0.0150, 0.0, 1.2, 6, 1},
        StructParams{ "H225", "E0", "D13", 0.0225, 0.0, 1.2, 6, 2},
        StructParams{ "H300", "E0", "D13", 0.0300, 0.0, 1.2, 6, 3},
// ---
        StructParams{ "H150", "E4", "D4", 0.0150, 0.0, 0.4, 2, 1},
        StructParams{ "H225", "E4", "D4", 0.0225, 0.0, 0.4, 2, 2},
        StructParams{ "H150", "E4", "D6", 0.0150, 0.0, 0.6, 3, 1},
        StructParams{ "H225", "E4", "D6", 0.0225, 0.0, 0.6, 3, 2},
        StructParams{ "H300", "E4", "D4", 0.0300, 0.0, 0.4, 2, 3},
        StructParams{ "H300", "E4", "D6", 0.0300, 0.0, 0.6, 3, 3},
        StructParams{ "H150", "E4", "D8", 0.0150, 0.0, 0.8, 4, 1},
        StructParams{ "H225", "E4", "D8", 0.0225, 0.0, 0.8, 4, 2},
        StructParams{ "H300", "E4", "D8", 0.0300, 0.0, 0.8, 4, 3},
    };
*/
    vector<StructParams> params{
        StructParams{ "H100", "E0", "D2", 0.0100, 0.0, 0.2, 0, 0},
        StructParams{ "H150", "E0", "D2", 0.0150, 0.0, 0.2, 0, 1},
        StructParams{ "H200", "E0", "D2", 0.0200, 0.0, 0.2, 0, 2},
        StructParams{ "H100", "E0", "D4", 0.0100, 0.0, 0.4, 1, 0},
        StructParams{ "H150", "E0", "D4", 0.0150, 0.0, 0.4, 1, 1},
        StructParams{ "H200", "E0", "D4", 0.0200, 0.0, 0.4, 1, 2},
        StructParams{ "H100", "E0", "D6", 0.0100, 0.0, 0.6, 2, 0},
        StructParams{ "H150", "E0", "D6", 0.0150, 0.0, 0.6, 2, 1},
        StructParams{ "H200", "E0", "D6", 0.0200, 0.0, 0.6, 2, 2},
    };

    TString graphName[] = {"Graph_from_exp_1","Graph_from_exp_15_25","Graph_from_exp_35_45","Graph_from_exp_m25_m15","Graph_from_exp_m45_m35"};
    TString graphNamePt[] = {"Graph_pt_from_exp_1","Graph_pt_from_exp_65_75"};
    TString rapRange[] = {"m00","12","34","m21","m43"};
    TString rapRangePt[] = {"m00","67"};
    TString rapName[] = {"-0.05 < y < 0.05","0.15 < y < 0.25","0.35 < y < 0.45","-0.25 < y < -0.15","-0.45 < y < -0.35"};
    TString rapNamePt[] = {"-0.05 < y < 0.05","0.65 < y < 0.75"};
    TString fileName = "hists2.root";
    TString pid[] = {"pidm211","pid211","pid2212"}; //  "pidm211","pid211","pid2212"
    Float_t yield_exp[] = { 17.1, 9.3, 124.1}; //  "pidm211","pid211","pid2212"

    QValue qval;

    TFile *inFile = new TFile();
    TFile *inFileExpPt = new TFile("AuAu_exp_Fig3.root","read");
    TH2D *hQ2Fit = new TH2D("hQ2FitHigh","Fit matrix of Q values for m_{t} spectra of #pi^{-}, #pi^{+} (from 400 MeV) and protons obtained using Q2 test; #delta; H;",7,-0.05,0.65,15,0.01575,0.02325);

    for (int j = 0; j < params.size(); ++j) 
    {
        auto param = params[j];
       // TString filePath = "~/lustre/hades/user/harabasz/HubbDeltCaseB_1000steps01_protons_req_110.9_histsHamiltonian_exptrapFireball_useExtrapSpec_interpolationLightCone_fixes_substeps_smoothed_Tf30_c/hists/"+
        TString filePath = "~/lustre/hades/user/harabasz/HubbDeltCaseA_1000steps01_protons_req_120.8_histsHamiltonian_exptrapFireball_useExtrapSpec_interpolationLightCone_fixes_substeps_smoothed_Tf30_c/hists/"+
            param.strHubble+"_"+param.strEpsilon+"_"+param.strDelta+"/"+fileName;
        inFile = TFile::Open(filePath);
        if (!inFile || inFile->IsZombie()) {
            cout << "File " << filePath.Data() << " doesn't exist!" << endl;
            continue;
        }
        qval = {0,0};

        TH1D *hRapidity;

        for(int l = 0; l < 5; l++)  //rap range loop
        {
            for(int k = 0; k < 3; k++)  //particle loop
           // for(int k = 0; k < 2; k++)  //particle loop
            {
                TH1D *hExp;
                TH1D *hModel;
                if (k < 2) { // for pions: pt
                    if (l >= 2) { // in this case there are only 2 rapidity ranges
                        continue;
                    }
                    hExp = (TH1D*) inFileExpPt->Get(Form("%s_%s",graphNamePt[l].Data(),pid[k].Data()));
                    hModel = (TH1D*) inFile->Get(Form("H0_pt_%s_%s_%s",param.ToString().Data(),pid[k].Data(),rapRangePt[l].Data()));
                  //  hModel->Scale(hExp->Interpolate(200)/hModel->Interpolate(200));
                } else { // for proton: mt
                    hExp = (TH1D*) inFile->Get(Form("%s_%s",graphName[l].Data(),pid[k].Data()));
                    hModel = (TH1D*) inFile->Get(Form("H0_%s_%s",pid[k].Data(),rapRange[l].Data()));
                }
                if (l == 0) {
                    hRapidity = (TH1D*) inFile->Get(Form("H0_rap_%s",pid[k].Data()));
                }
                bool pim = false;
                if(k == 0 || k == 1)
                    pim = true;

                if (hModel != nullptr && hRapidity != nullptr) {
                    Float_t yield = hRapidity->Integral("width");
                    hModel->Scale(yield_exp[k]/yield);
                    qval = append(qval,testQ2(hExp,hModel,pim));
                }

                delete hExp;
                delete hModel;
            }  
        }
        cout << "No. entries: \t" << qval.dof << endl;
        double fitQ = TMath::Sqrt((double) qval.qVal/qval.dof);
        if (TMath::Finite(fitQ)) {
            hQ2Fit->SetBinContent(param.binx+1,param.biny+1,fitQ);
            hQ2Fit->GetYaxis()->SetBinLabel(param.biny+1,TString::Format("%.4f",param.hubble));
            hQ2Fit->GetXaxis()->SetBinLabel(param.binx+1,TString::Format("%.1f",param.delta));
        }
        inFile->Close("R");
    }

    TFile *outFIle = new TFile("./fitOutput/fitResHigh.root","recreate");

    TCanvas *canvas = new TCanvas("q2High","q2High",1600,900);

    hQ2Fit->Draw("text boxz");
    canvas->SaveAs("./fitOutput/Q2totalH0_pipimprot.png");

    outFIle->cd();
    hQ2Fit->Write();
    canvas->Write();

    outFIle->Close();
}
