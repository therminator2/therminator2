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

#include <stdio.h>
#include <fstream>
#include <TDatime.h>
#include <TString.h>
#include "Integrator.h"
#include <TMath.h>
#include "THGlobal.h"

// User-End Models
#include "Model_KrakowSFO.h"
#include "Model_BlastWave.h"
#include "Model_BWA.h"
#include "Model_Lhyquid3D.h"
#include "Model_Lhyquid2DBI.h"
#include "Model_SR.h"
/**********************************************************************************************
 * // [2] Include your Model_* class header file
 * #include "Model_Example.h"
 **********************************************************************************************/

using namespace std;
using namespace TMath;

extern void     AddLogEntry(const char* aEntry);
extern void     CopyINIFile();
extern TString  sEventDIR;
extern int      sModel;
extern int      sSeed;

Integrator::Integrator(ParticleDB *mDB)
: mNSamples(0), mTolerance(0), mToleranceInterval(0),  mToleranceNSuccessive(0), mRandom(0), mFOModel(0), mDB(mDB)
{
}

Integrator::Integrator(Configurator *aMainConfig, ParticleDB *aDB) : mDB(aDB)
{ 
  mRandom = new TRandom2();
#ifdef _ROOT_4_
  mRandom->SetSeed2(41321 + sSeed, 8457);
#else
  mRandom->SetSeed(41321 + sSeed);
#endif

  try {
    mNSamples	        = (aMainConfig->GetParameter("MaxIntegrateSamples")).Atoi();
    mTolerance	        = (aMainConfig->GetParameter("IntegTolerance")).Atof();
    mToleranceInterval	= (aMainConfig->GetParameter("IntegToleranceInterval")).Atof();
    mToleranceNSuccessive	= (aMainConfig->GetParameter("IntegToleranceNSuccessive")).Atoi();
  }
  catch (TString &tError) {
    PRINT_MESSAGE("<EventGenerator::ReadParameters>\tCaught exception " << tError);
    PRINT_MESSAGE("\tDid not find one of the necessary parameters in the parameters file.");
    exit(_ERROR_CONFIG_PARAMETER_NOT_FOUND_);
  }

  switch (sModel) {
// HYDRO INSPIRED
    case 0:
      mFOModel = new Model_KrakowSFO(mRandom, aMainConfig);
      break;
    case 1:
      mFOModel = new Model_BlastWave(mRandom, aMainConfig);
      break;
    case 2:
    case 3:
    case 4:
    case 5:
    case 6:
      mFOModel = new Model_BWA(mRandom, aMainConfig);
      break;
// HYDRO BASED
    case 10:
      mFOModel = new Model_Lhyquid3D(mRandom, aMainConfig);
      break;
    case 11:
      mFOModel = new Model_Lhyquid2DBI(mRandom, aMainConfig);
      break;
 // USER DEFINED
    case 99:
      Model_SR *tModel_SR = new Model_SR(mRandom, aMainConfig);
      mFOModel = tModel_SR;
      double tProtonsReq = tModel_SR->GetProtonsReq();
      if (tProtonsReq > 0) {
          AdjustRadius(tModel_SR, tProtonsReq);
      }
      break;
/**********************************************************************************************
 * // [3] add a case for your Model_*
 * case 99:
 *   mFOModel = new Model_Example(mRandom);
 *   break;
 **********************************************************************************************/
  };
  CopyINIFile();
}

Integrator::~Integrator()
{
  delete mRandom;
  delete mFOModel;
};

Model* Integrator::GetModel()
{
  return mFOModel;
}

void Integrator::GenerateParticles(ParticleType* aPartType, int aPartCount, list<Particle>* aParticles)
{
  int	   tIter = 0;
  double   tFMax;
  double   tVal;
  double   tValTest;
  Particle* tParticle; 
 
  PRINT_DEBUG_3("Integrator::GenerateParticles\t "<< aPartType->GetName() <<" B:"<< aPartType->GetBarionN() <<" I3:"<< aPartType->GetI3() <<" S:"<< aPartType->GetStrangeN()<<" C:"<< aPartType->GetCharmN());
  tFMax = aPartType->GetMaxIntegrand();
  while (tIter < aPartCount) {
    tVal      = mFOModel->GetIntegrand(aPartType,true,false).first;
    tValTest  = mRandom->Rndm() * tFMax;

 //   cout<<pdg<<"  tFMax : "<<tFMax<<"  tVal : "<<tVal<<"  tValTest : "<<tValTest<<" tIter :  "<<tIter<<"  aPartCount :  "<<aPartCount<<endl;
    if (tValTest<tVal) {
    //    cout<<"przeszedl test !!!"<<endl;
	tParticle = new Particle(aPartType);
	mFOModel->SetParticlePX(tParticle);

//	Float_t masa = sqrt(pow(tParticle->e,2) - pow(tParticle->px,2) - pow(tParticle->py,2) - pow(tParticle->pz,2));
//	if (Abs(pdg) == 2224 || Abs(pdg) == 2214 || Abs(pdg) == 2114 || Abs(pdg) == 1114)  cout<<"masa delty : "<<masa<<"  ";
	aParticles->push_back(*tParticle);
	tIter++;
	delete tParticle;
    }
//    cout<<"przeszedl test"<<endl;
  }
//    cout<<"przeszedl test 2 "<<endl;

}

void Integrator::SetMultiplicities()
{
  // Make or read table with probabilities
  ifstream tFileIn;
  ofstream tFileOut;
  TDatime  tDate;
  char     tBuff[2*kFileNameMaxChar];
  char     tMultiName[kFileNameMaxChar];
  char     tPart[100];
  double   tMaxInt;
  double   tMulti;

  sprintf(tMultiName,"%sfmultiplicity_%s.txt",sEventDIR.Data(),mFOModel->GetHash());

  tFileIn.open(tMultiName);
  if ((tFileIn) && (tFileIn.is_open())) {
    PRINT_DEBUG_1("<Integrator::SetMultiplicities>\tReading Max Integrand and Multiplicity values from " << tMultiName);
    while (!tFileIn.eof()) {
      *tPart = 0;
      tFileIn >> tPart;
      if(!(*tPart) || (*tPart == '#')) {
	tFileIn.getline(tPart,100);
	continue;
      }
      tFileIn >> tMaxInt >> tMulti;
      mDB->GetParticleType(tPart)->SetMaxIntegrand(tMaxInt);
      mDB->GetParticleType(tPart)->SetMultiplicity(tMulti);
      PRINT_DEBUG_2("\t"<<tPart << " " << tMaxInt << " " << tMulti);
    }
    tFileIn.close();
    sprintf(tBuff,"[input]\t%s",tMultiName);
    AddLogEntry(tBuff);
  } else {
    char tTempName[kFileNameMaxChar];
    sprintf(tTempName,"%sfmultiplicity_%s.tmp",sEventDIR.Data(),mFOModel->GetHash());
    tFileOut.open(tTempName);
    if ((tFileOut) && (tFileOut.is_open())) {
      PRINT_DEBUG_1("<Integrator::SetMultiplicities>\tMax Integrand and Multiplicity file " << tMultiName << " not found.");
      tDate.Set();
      PRINT_MESSAGE("["<<tDate.AsSQLString() << "]\tCalculating Max Integrand and Multiplicity");
      tFileOut << mFOModel->GetDescription();
      tFileOut << endl;
      tFileOut << "# Particle name\tMax integrand\tMultiplicity" << endl;
      for(int tIter = 0; tIter < mDB->GetParticleTypeCount(); tIter++) {
        tMulti  = Integrate(mDB->GetParticleType(tIter));
        tMaxInt = mDB->GetParticleType(tIter)->GetMaxIntegrand();
        tFileOut << mDB->GetParticleType(tIter)->GetName() << '\t' << tMaxInt << '\t' << tMulti << endl;
	cout << "\r\tparticle ("<< (tIter + 1) << "/" << mDB->GetParticleTypeCount() << "): " << mDB->GetParticleType(tIter)->GetName();
	cout.flush();
      }
      cout << endl;
      tFileOut.close();
      if(rename(tTempName,tMultiName) != 0) {
        PRINT_MESSAGE("<Integrator::SetMultiplicities>\tUnable to rename temp file to " << tMultiName);
        exit(_ERROR_GENERAL_FILE_NOT_FOUND_);
      }
    } else {
      PRINT_MESSAGE("<Integrator::SetMultiplicities>\tUnable to create file " << tMultiName);
      exit(_ERROR_GENERAL_FILE_NOT_FOUND_);
    }
    sprintf(tBuff,"[output]\t%s\tfmultiplicity_%s.txt",sEventDIR.Data(),mFOModel->GetHash());
    AddLogEntry(tBuff);
  }
}

void Integrator::Randomize()
{
  TDatime tDate;
#ifdef _ROOT_4_
  mRandom->SetSeed2(tDate.Get(), (tDate.Get() % 11) * 7 + (tDate.Get() / 7));
#else
  mRandom->SetSeed(tDate.Get());
#endif
}

double Integrator::Integrate(ParticleType* aPartType)
{
  double tMaxInt;
  double tMulti;
  double tVolume;
  double tVal;
  int    tIter;
  
  tMaxInt = 0.0;
  tMulti  = 0.0;

//  mRandom->SetSeed(41321);

  Int_t aOversamp = 1;

  if (strcmp(aPartType->GetName(),"Dl1232mnb")==0 ||
      strcmp(aPartType->GetName(),"Dl1232zrb")==0 ||
      strcmp(aPartType->GetName(),"Dl1232plb")==0 ||
      strcmp(aPartType->GetName(),"Dl1232ppb")==0 ||
      strcmp(aPartType->GetName(),"Dl1232min")==0 ||
      strcmp(aPartType->GetName(),"Dl1232zer")==0 ||
      strcmp(aPartType->GetName(),"Dl1232plu")==0 ||
      strcmp(aPartType->GetName(),"Dl1232plp")==0 ||
      strcmp(aPartType->GetName(),"Lm2350zer")==0 ||
      strcmp(aPartType->GetName(),"Lm2350zrb")==0 ||
      strcmp(aPartType->GetName(),"Lm2110zer")==0 ||
      strcmp(aPartType->GetName(),"Lm2110zrb")==0 ||
      strcmp(aPartType->GetName(),"Lm2100zer")==0 ||
      strcmp(aPartType->GetName(),"Lm2100zrb")==0 ||
      strcmp(aPartType->GetName(),"Lm1890zer")==0 ||
      strcmp(aPartType->GetName(),"Lm1890zrb")==0 ||
      strcmp(aPartType->GetName(),"Lm1830zer")==0 ||
      strcmp(aPartType->GetName(),"Lm1830zrb")==0 ||
      strcmp(aPartType->GetName(),"Lm1820zer")==0 ||
      strcmp(aPartType->GetName(),"Lm1820zrb")==0 ||
      strcmp(aPartType->GetName(),"Lm1810zer")==0 ||
      strcmp(aPartType->GetName(),"Lm1810zrb")==0 ||
      strcmp(aPartType->GetName(),"Lm1800zer")==0 ||
      strcmp(aPartType->GetName(),"Lm1800zrb")==0 ||
      strcmp(aPartType->GetName(),"Lm1690zer")==0 ||
      strcmp(aPartType->GetName(),"Lm1690zrb")==0 ||
      strcmp(aPartType->GetName(),"Lm1670zer")==0 ||
      strcmp(aPartType->GetName(),"Lm1670zrb")==0 ||
      strcmp(aPartType->GetName(),"Lm1600zer")==0 ||
      strcmp(aPartType->GetName(),"Lm1600zrb")==0 ||
      strcmp(aPartType->GetName(),"Lm1520zer")==0 ||
      strcmp(aPartType->GetName(),"Lm1520zrb")==0 ||
      strcmp(aPartType->GetName(),"Lm1405zer")==0 ||
      strcmp(aPartType->GetName(),"Lm1405zrb")==0 ||
      strcmp(aPartType->GetName(),"Lm1115zer")==0 ||
      strcmp(aPartType->GetName(),"Lm1115zrb")==0 )
  {
    aOversamp = 10;
  }

  Int_t aNSamplesActual = 0;
  Double_t aMultiPrev = 0;
  Int_t aCountSmallChange = 0;

  for (tIter = 0; tIter < mNSamples * aOversamp; tIter++) 
  {
    std::pair<double, double> tIntegrands = mFOModel->GetIntegrand(aPartType,true);
    tVal = tIntegrands.first;
    // A single non-finite sample makes the multiplicity NaN, and the events nearly empty
    if (!TMath::Finite(tVal)) {
      PRINT_MESSAGE("<Integrator::Integrate>\tNon-finite integrand " << tVal << " for " << aPartType->GetName()
                    << " after " << tIter << " samples: the parameters of the freeze-out model are not valid");
      exit(_ERROR_GENERAL_UNSUPORTED_VALUE_);
    }

    if (tVal>tMaxInt) 
      tMaxInt = tVal;

    tMulti += tVal;
    aNSamplesActual += 1;

    tVal = tIntegrands.second;
    tVolume += tVal;

    // was: if (tIter % (mNSamples / 100000) == 0) { 
    // if (tIter % (mNSamples / 100000) == 0) { 
    if (tIter % (mToleranceInterval) == 0) { 
        // (mp - m/sa) / (m/sa) = (mp*sa - m)/m
       // if (tIter > 0 && (TMath::Abs(aMultiPrev * aNSamplesActual - tMulti) / tMulti < 1e-5)) { // was 1e-5
        if (tIter > 0 && (TMath::Abs(aMultiPrev * aNSamplesActual - tMulti) / tMulti < mTolerance)) { // was 1e-5
            aCountSmallChange++;
            if (aCountSmallChange >= mToleranceNSuccessive) {
                cout << "Error small enough. Interrupted after " << tIter << " iterations " << " out of " << mNSamples * aOversamp << ": " << tMulti << " - " << aMultiPrev * aNSamplesActual << endl;
                break;
            }
        } else {
            aCountSmallChange = 0;
        }
        aMultiPrev = tMulti / aNSamplesActual; // Store divided by the number of samples
    }

  }
  tMulti *= mFOModel->GetHyperCubeVolume() / (1.0 * aNSamplesActual);
  tVolume *= 2 * TMath::Pi() * TMath::Pi() * mFOModel->GetHyperCubeVolume() / (1.0 * aNSamplesActual) * TMath::Power(kHbarC, 3)/3;
  aPartType->SetMaxIntegrand(tMaxInt);
  aPartType->SetMultiplicity(tMulti);

  return tMulti;
}

// Finds the radius at which the multiplicity of protons is aRequiredProtons. A single integration has a statistical
// error of a few per cent, much more than the wanted precision: the multiplicity at a radius is the average of
// kAveraged integrations, with the error of the average from their spread. The multiplicity grows about like R^3,
// so the radius is scaled with (required / average)^(1/3), until the required multiplicity is within
// max(kTolerance, 2 * error) of the average.
void Integrator::AdjustRadius(Model_SR * aModel, double aRequiredProtons) {
  static const Double_t kTolerance = 0.05;
  static const Int_t kAveraged = 16;
  static const Int_t kMaxRounds = 10;
  ParticleType *tProtonType = this->mDB->GetParticleType("pr0938plu");
  // Average multiplicity of protons at the current radius, and its error
  auto tAverage = [&](Double_t &aError) {
    Double_t tSum = 0, tSum2 = 0;
    for (Int_t i = 0; i < kAveraged; i++) {
      Double_t tMult = this->Integrate(tProtonType);
      tSum += tMult;
      tSum2 += tMult * tMult;
    }
    Double_t tMean = tSum / kAveraged;
    aError = TMath::Sqrt(TMath::Max(0., tSum2 / kAveraged - tMean * tMean) / (kAveraged - 1));
    return tMean;
  };
  // Beyond this radius the flow is faster than light: the radius stays below it, halving the distance to it
  // when a step would cross it, after checking once that the required multiplicity is reached below it
  Double_t tLimitR = 0.999 * aModel->GetMaxR();
  bool tLimitChecked = false;
  Double_t tError;
  Double_t tMult = tAverage(tError);
  for (Int_t tRound = 1; ; tRound++) {
    Double_t tOldR = aModel->GetR();
    cout << "Round " << tRound << ": radius " << tOldR * kHbarC << " fm, multiplicity of protons " << tMult << " +- "
         << tError << " (average of " << kAveraged << "), required " << aRequiredProtons << endl;
    if (TMath::Abs(tMult - aRequiredProtons) <= TMath::Max(kTolerance, 2 * tError)) break;
    if (tRound == kMaxRounds) {
      PRINT_MESSAGE("<Integrator::AdjustRadius>\tNo convergence after " << kMaxRounds << " rounds, using the radius "
                    << tOldR * kHbarC << " fm");
      break;
    }
    Double_t tNewR = tOldR * TMath::Power(aRequiredProtons / tMult, 1./3);
    if (!(tNewR < tLimitR)) {
      if (!tLimitChecked) {
        aModel->SetR(tLimitR);
        Double_t tLimitError;
        Double_t tLimitMult = tAverage(tLimitError);
        if (tLimitMult + 2 * tLimitError < aRequiredProtons) {
          PRINT_MESSAGE("<Integrator::AdjustRadius>\tThe required multiplicity of protons " << aRequiredProtons
                        << " needs a flow faster than light: at the largest radius " << tLimitR * kHbarC
                        << " fm the multiplicity is " << tLimitMult << " +- " << tLimitError);
          exit(_ERROR_GENERAL_UNSUPORTED_VALUE_);
        }
        tLimitChecked = true;
      }
      tNewR = 0.5 * (tOldR + tLimitR);
    }
    aModel->SetR(tNewR);
    tMult = tAverage(tError);
  }
}
