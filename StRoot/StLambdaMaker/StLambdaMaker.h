#ifndef StLambdaMaker_h
#define StLambdaMaker_h

#include "StMaker.h"
#include "TString.h"
#include "TVector3.h"

class TFile;
class TTree;
class TH1D;
class TClonesArray;
class StPicoEvent;
class StPicoTrack;

class StLambdaMaker : public StMaker {
 public:
  StLambdaMaker(const char *name, const char *outName);
  virtual ~StLambdaMaker();
  
  virtual Int_t Init();
  virtual Int_t Make();
  virtual Int_t Finish();

  bool EventSelection(StPicoEvent *event);
  bool TrackSelection(StPicoTrack *track, TVector3 vtx);

 private:
  TString fOutName;
  TFile *fOutFile;
  TTree *fTree;

  TH1D *h_nEvents;
  TH1D *h_multiplicity;
  TH1D *h_pVtx_z;

  StPicoEvent *fEventOut;
  TClonesArray *fPosTracksArray;
  TClonesArray *fNegTracksArray;
  TClonesArray *fPosDcaMomArray;
  TClonesArray *fNegDcaMomArray;
  TClonesArray *fDecayVertexArray;
  
  // New: Arrays for full TOF Traits
  TClonesArray *fPosBTofTraitsArray;
  TClonesArray *fNegBTofTraitsArray;

  ClassDef(StLambdaMaker, 1)
};

#endif