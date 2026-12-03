#ifndef STRUCT_PARAMS_H
#define STRUCT_PARAMS_H

struct StructParams {
    TString strHubble;
    TString strEpsilon;
    TString strDelta;
    Float_t hubble;
    Float_t epsilon;
    Float_t delta;
    Int_t binx;
    Int_t biny;
    TString ToString() {
        return strHubble + "_" + strEpsilon + "_" + strDelta;
    }
};

#endif
