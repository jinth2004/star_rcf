void runLambdaMaker(TString fileList = "input.list", TString outFile = "output.root") 
{
    // 1. Load Libraries
    gROOT->Macro("loadMuDst.C");
    gSystem->Load("StPicoEvent");
    gSystem->Load("StPicoDstMaker");
    gSystem->Load("StLambdaMaker");

    // 2. Suppress Messenger Output (to be sure)


    // 3. Setup Chain and Makers
    StChain* chain = new StChain();
    StPicoDstMaker* picoMaker = new StPicoDstMaker(StPicoDstMaker::IoRead, fileList.Data(), "picoDst");
    StLambdaMaker* lambdaMaker = new StLambdaMaker("LambdaMaker", outFile.Data());

    // 4. Initialize
    chain->Init();

    // 5. Manual Event Loop
    TChain* inputChain = picoMaker->chain();
    int totalEntries = inputChain->GetEntries();
    cout << "Starting manual loop for " << totalEntries << " entries..." << endl;

    // if (totalEntries > 10000) totalEntries = 10000; // limit for testing
    for (int i = 0; i < totalEntries; i++) {
        // prin out every 1000 events to monitor progress
        // if (i % 10 == 0) {
        //     cout << "Processing entry " << i << " / " << totalEntries << endl;
        // }
        // IMPORTANT: Clear transient data from the previous event to avoid memory bloat
        chain->Clear(); 

        // Manually trigger the chain's Make logic for the current event index
        // This ensures StPicoDstMaker loads entry 'i' before StLambdaMaker processes it
        Int_t status = chain->Make(i);

        // Check for end-of-file or fatal errors
        if (status == kStEOF || status == kStFatal) break;
    }

    // 6. Finish
    chain->Finish();
    delete chain;
    
    cout << "Processing complete! Output saved to: " << outFile << endl;
}