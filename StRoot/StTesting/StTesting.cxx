#include "TSystem.h"
#include "TClonesArray.h"
#include "TChain.h"
#include "TFile.h"
#include <fstream>
#include <iostream>
#include <string>
#include "TH1D.h"

#include "StTesting.h"
#include "StPicoEvent/StPicoEvent.h"
#include "StPicoEvent/StPicoTrack.h"

using namespace std;

ClassImp(StTesting)

StTesting::StTesting() 
{
}

StTesting::~StTesting() 
{
}

void StTesting::Make(TString listFile, TString outputFileName) 
{
    TChain *chain = new TChain("PicoDst");
    
    std::ifstream infile(listFile.Data());
    std::string line;
    
    if (infile.is_open()) {
        int fileCount = 0;
        while (std::getline(infile, line)) {
            if (!line.empty()) {
                chain->Add(line.c_str());
                fileCount++;
            }
            if (fileCount >= 100){
                break; // limit to 100 files for testing
            }
        }
        infile.close();
        std::cout << "Successfully added " << fileCount << " files to the chain.\n";
    } else {
        std::cout << "Error: Could not open " << listFile << "\n";
        return; 
    }

    std::cout << "Number of entries: " << chain->GetEntries() << "\n";
    chain->SetBranchStatus("*", 0);      
    chain->SetBranchStatus("Event*", 1); 
    chain->SetBranchStatus("Track*", 1); 

    TClonesArray *tracks = new TClonesArray("StPicoTrack");
    TClonesArray *picoEvents = new TClonesArray("StPicoEvent");
    chain->SetBranchAddress("Event", &picoEvents);
    chain->SetBranchAddress("Track", &tracks);

    TFile *file = new TFile(outputFileName, "RECREATE");
    file->cd();

    TH1D *h_nEvents = new TH1D("h_nEvents", "Number of Events Processed", 1, 0.5, 1.5);
    TH1D *h_Multiplicity_epd_trigger = new TH1D("h_Multiplicity_epd_trigger", "Multiplicity for EPD Triggered Events; GRefMult; Counts", 100, 0, 1000);
    TH1D *h_Multiplicity_vpd_mb = new TH1D("h_Multiplicity_vpd_mb", "Multiplicity for VPD MB Triggered Events; GRefMult; Counts", 100, 0, 1000);


    Long64_t nEntries = chain->GetEntries();

    // nEntries = 100000; // limit for testing
    for (Long64_t i = 0; i < nEntries; ++i)
    {
        h_nEvents->Fill(1);
        chain->GetEntry(i);
        StPicoEvent *picoEvent = (StPicoEvent *)picoEvents->At(0);
        
        if (!picoEvent) continue;

        const int n_tracks = tracks->GetEntries();
        
        if (i % 1000 == 0)
        {
            std::cout << "Processed " << i << " / " << nEntries << " events.\n";
        }

        if (picoEvent->isTrigger(27)) // EPD trigger
        {
            h_Multiplicity_epd_trigger->Fill(picoEvent->grefMult());
        }
        else if (picoEvent->isTrigger(600031)) // VPD MB trigger
        {
            h_Multiplicity_vpd_mb->Fill(picoEvent->grefMult());
        }

        // for (int j = 0; j < n_tracks; ++j)
        // {
        //     StPicoTrack *track = (StPicoTrack *)tracks->At(j);
        //     if (!track) continue;

        // } // end of track loop

    } // end of event loop

    file->Write();
    file->Close();

    delete file;
    delete tracks;
    delete picoEvents;
    delete chain;

    std::cout << "Wrote histograms to " + outputFileName + "\n";
}