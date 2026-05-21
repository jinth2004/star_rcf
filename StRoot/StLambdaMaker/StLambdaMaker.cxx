#include "StLambdaMaker.h"
#include "StPicoDstMaker/StPicoDstMaker.h"
#include "StPicoEvent/StPicoDst.h"
#include "StPicoEvent/StPicoEvent.h"
#include "StPicoEvent/StPicoTrack.h"
#include "StPicoEvent/StPicoBTofPidTraits.h"
#include "StPicoEvent/StPicoPhysicalHelix.h"

#include "TFile.h"
#include "TH1D.h"
#include "TTree.h"
#include "TClonesArray.h"
#include "TVector3.h"

ClassImp(StLambdaMaker)

int quick_pid(Float_t nSigmaPi, Float_t nSigmaP);
std::pair<double, double> find_AP_parameters(const TVector3 p1, const TVector3 p2);

const double mom_to_right_scale = 10e-15; 

StLambdaMaker::StLambdaMaker(const char *name, const char *outName) 
  : StMaker(name), fOutName(outName), fOutFile(0), fTree(0),
    fEventOut(0), fPosTracksArray(0), fNegTracksArray(0),
    fPosDcaMomArray(0), fNegDcaMomArray(0), fDecayVertexArray(0),
    fPosBTofTraitsArray(0), fNegBTofTraitsArray(0)
{
}

StLambdaMaker::~StLambdaMaker() {}

Int_t StLambdaMaker::Init() 
{
    fOutFile = new TFile(fOutName.Data(), "RECREATE");

    h_nEvents = new TH1D("h_nEvents", "Events;Events;Counts", 1, 0.5, 1.5);
    h_multiplicity = new TH1D("h_multiplicity", "Mult;Mult;Counts", 100, 0, 1000);
    h_pVtx_z = new TH1D("h_pVtx_z", "VtxZ;z (cm);Counts", 100, -100, 100);

    fTree = new TTree("EventTree", "Tree of Selected Events");
    
    fEventOut = new StPicoEvent();
    fPosTracksArray = new TClonesArray("StPicoTrack");
    fNegTracksArray = new TClonesArray("StPicoTrack");
    fPosDcaMomArray = new TClonesArray("TVector3");
    fNegDcaMomArray = new TClonesArray("TVector3");
    fDecayVertexArray = new TClonesArray("TVector3");
    
    // New: Initialize arrays for StPicoBTofPidTraits
    fPosBTofTraitsArray = new TClonesArray("StPicoBTofPidTraits");
    fNegBTofTraitsArray = new TClonesArray("StPicoBTofPidTraits");

    fTree->Branch("Event", &fEventOut);
    fTree->Branch("PosTracks", &fPosTracksArray);
    fTree->Branch("NegTracks", &fNegTracksArray);
    fTree->Branch("PosDcaMom", &fPosDcaMomArray);
    fTree->Branch("NegDcaMom", &fNegDcaMomArray);
    fTree->Branch("DecayVertex", &fDecayVertexArray);
    fTree->Branch("PosBTofTraits", &fPosBTofTraitsArray);
    fTree->Branch("NegBTofTraits", &fNegBTofTraitsArray);

    return kStOK;
}

Int_t StLambdaMaker::Make() 
{
    StPicoDstMaker *picoReader = (StPicoDstMaker*)GetMaker("picoDst");
    if (!picoReader) return kStWarn;
    StPicoDst *picoDst = picoReader->picoDst();
    if (!picoDst) return kStWarn;

    StPicoEvent *event = picoDst->event();
    if (!EventSelection(event)) return kStOK;

    h_nEvents->Fill(1);
    TVector3 pVtx = event->primaryVertex();
    h_pVtx_z->Fill(pVtx.z());

    fPosTracksArray->Clear(); 
    fNegTracksArray->Clear(); 
    fPosDcaMomArray->Clear();
    fNegDcaMomArray->Clear();
    fDecayVertexArray->Clear();
    fPosBTofTraitsArray->Clear();
    fNegBTofTraitsArray->Clear();
    
    *fEventOut = *event;
    int nTracks = picoDst->numberOfTracks();
    h_multiplicity->Fill(nTracks);
    double bField = event->bField();

    std::vector<int> pos_idx, neg_idx;
    for (int i = 0; i < nTracks; i++) {
        StPicoTrack *tr = picoDst->track(i);
        if (TrackSelection(tr, pVtx) == false) continue;
        if (tr->charge() > 0 && tr->nSigmaProton() < 3) pos_idx.push_back(i);
        else if (tr->charge() < 0 && tr->nSigmaPion() < 3) neg_idx.push_back(i);
        else continue;
    }

    int savedPairs = 0;
    for (size_t i = 0; i < pos_idx.size(); i++) {
        StPicoTrack* pTrk = picoDst->track(pos_idx[i]);
        StPicoPhysicalHelix p_hel = pTrk->helix(bField);
        
        for (size_t j = 0; j < neg_idx.size(); j++) {
            StPicoTrack* nTrk = picoDst->track(neg_idx[j]);
            StPicoPhysicalHelix n_hel = nTrk->helix(bField);
            
            std::pair<double, double> path = p_hel.pathLengths(n_hel);
            TVector3 pos_dcaPoint = p_hel.at(path.first);
            TVector3 neg_dcaPoint = n_hel.at(path.second);
            
            if ((pos_dcaPoint - neg_dcaPoint).Mag() > 0.5) continue;

            TVector3 p_mom = p_hel.momentumAt(path.first, bField) * mom_to_right_scale;
            TVector3 n_mom = n_hel.momentumAt(path.second, bField) * mom_to_right_scale;
            TVector3 parent_pos = (pos_dcaPoint + neg_dcaPoint) * 0.5;
            
            StPicoPhysicalHelix parent_Helix(p_mom + n_mom, parent_pos, bField, 0);
            if (parent_Helix.distance(pVtx, true) > 0.5) continue;

            std::pair<double, double> ap = find_AP_parameters(p_mom, n_mom);
            if (ap.first > 0.5 && ap.first < 0.86 && ap.second > 0.06 && ap.second < 0.11) {
                new((*fPosTracksArray)[savedPairs]) StPicoTrack(*pTrk);
                new((*fNegTracksArray)[savedPairs]) StPicoTrack(*nTrk);
                new((*fPosDcaMomArray)[savedPairs]) TVector3(p_mom);
                new((*fNegDcaMomArray)[savedPairs]) TVector3(n_mom);
                new((*fDecayVertexArray)[savedPairs]) TVector3(parent_pos);

                // TOF Logic: Copy traits if they exist
                int pTofIdx = pTrk->bTofPidTraitsIndex();
                int nTofIdx = nTrk->bTofPidTraitsIndex();

                if(pTofIdx >= 0) {
                    StPicoBTofPidTraits *pTof = picoDst->btofPidTraits(pTofIdx);
                    new((*fPosBTofTraitsArray)[savedPairs]) StPicoBTofPidTraits(*pTof);
                }
                if(nTofIdx >= 0) {
                    StPicoBTofPidTraits *nTof = picoDst->btofPidTraits(nTofIdx);
                    new((*fNegBTofTraitsArray)[savedPairs]) StPicoBTofPidTraits(*nTof);
                }
                
                savedPairs++;
            }
        }
    }
    if (savedPairs > 0) fTree->Fill();
    return kStOK;
}

bool StLambdaMaker::EventSelection(StPicoEvent *event) {
    if (!event) return false;
    if (event->isTrigger(600031) != true) return false;
    if (std::abs(event->primaryVertex().z()) > 30) return false;
    if (event->grefMult() < 100) return false;
    return true; 
}

bool StLambdaMaker::TrackSelection(StPicoTrack *track, TVector3 vtx) {
    if (!track) return false; 
    if (quick_pid(track->nSigmaPion(), track->nSigmaProton()) == -1) return false; 
    if (track->gDCA(vtx).Mag() < 1) return false;
    return true; 
}

int quick_pid(Float_t nSigmaPi, Float_t nSigmaP) {
    if (std::abs(nSigmaPi) < 3) return 1;
    else if (std::abs(nSigmaP) < 3) return 2;
    else return -1;
}

std::pair<double, double> find_AP_parameters(const TVector3 p1, const TVector3 p2) {
    TVector3 pParent = p1 + p2;
    double pl1 = p1.Dot(pParent) / pParent.Mag();
    double pl2 = p2.Dot(pParent) / pParent.Mag();
    double denom = pl1 + pl2;
    if (denom == 0.0) return {-999.0, -999.0};
    return {(pl1 - pl2) / denom, p1.Perp(pParent)};
}

Int_t StLambdaMaker::Finish() {
    fOutFile->cd();
    h_nEvents->Write();
    h_multiplicity->Write();
    h_pVtx_z->Write();
    fTree->Write();
    fOutFile->Close();
    return kStOK;
}