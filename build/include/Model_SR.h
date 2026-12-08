/********************************************************************************
 *                                                                              *
 *             THERMINATOR 2: THERMal heavy-IoN generATOR 2                     *
 *                                                                              *
 * Version:                                                                     *
 *      Release, 2.0.3, 1 February 2011                                         *
 *                                                                              *
 * Authors:                                                                     *
 *      Radoslaw Ryblewski   (Radoslaw.Ryblewski@ifj.edu.pl)                    *
 *                                                                              *
 *                                                                              *
 *                                                                              *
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

#ifndef _TH2_MODEL_SR_H_
  #define _TH2_MODEL_SR_H_

#include "Model.h"
#include "Thermodynamics.h"

class Model_SR
: public Model
{
  public:
    Model_SR();
    Model_SR(TRandom2* aRandom, Configurator *aMainConfig);
    ~Model_SR();
    
    std::pair<double, double> GetIntegrand(ParticleType* aPartType, bool finiteWidth, bool positionDistribution = false);
    void   AddParameterBranch(TTree* aTree);
    double GetT0() const { return mT0 * kHbarC; }
    double GetR() const { return mR; }
    double GetProtonsReq() const { return mProtonsReq; }
    // Parameters of the flow profile: H (GeV), delta and epsilon
    double GetH() const { return mH; }
    double GetDelta() const { return mDel; }
    double GetEpsilon() const { return mEps; }
    // Sets the radius (GeV^-1) and the volume of the hypercube the integrand is sampled in, which depends on it
    void SetR(const double aR);
    // Largest radius (GeV^-1) at which the flow velocity stays below c everywhere in the source: along z it is
    // sqrt(1 + delta) tanh(H r), in general sqrt(1 + delta cos(2 theta)) tanh(H r); infinite if it stays below c
    double GetMaxR() const;

  protected:
    Thermodynamics* mThermo;
    double mR;
    double mH;
    double mA;  
    double mT0;
    double mDel;
    double mEps;
    double mGammaS;
    double mProtonsReq;

    
  private:
    void Description();
    void ReadParameters();
    bool PointInGrid(Vector3D *aV, double aX, double aY, double aZ, unsigned int &aI, unsigned int &aJ, unsigned int &aK);
    void GetGridAxisPoint(double aMin, double aMax, double aPts, double aVal, unsigned int &aRoundN, double &aRoundError);

};

#endif

/*! @file Model_SR.h
 * @brief Definition of Model_SR class. Simmens-Rasmussen freeze-out Model.
 */
/*! @class Model_SR
 *  
 *  NEEDS THE UPDATE (RR)
 * 
 */
