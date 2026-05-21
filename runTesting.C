void runTesting(TString fileList = "input.list", TString outFileName = "output_testing.root") 
{
    gSystem->Load("libStarClassLibrary.so");
    gSystem->Load("libStarRoot.so");
    gSystem->Load("St_base");
    gSystem->Load("StChain");
    gSystem->Load("StEvent");
    gSystem->Load("libStDb_Tables.so");
    gSystem->Load("libgeometry_Tables.so");
    gSystem->Load("StEmcUtil");

    gSystem->Load("StStrangeMuDstMaker");
    gSystem->Load("StMuDSTMaker");

    gSystem->Load("StPicoEvent");
    gSystem->Load("StTesting");

    StTesting *tester = new StTesting();
    
    tester->Make(fileList, outFileName);
    
    delete tester;
}