#ifndef ST_TESTING_H
#define ST_TESTING_H

#include "TString.h"

class StTesting {
public:
    StTesting();
    ~StTesting();

    void Make(TString listFile = "input.list", TString outputFileName = "output.root");

private:
    ClassDef(StTesting, 1)
};
#endif // ST_TESTING_H