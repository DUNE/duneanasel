#include "duneanaobj/StandardRecord/StandardRecord.h"

#include "duneanasel/nd/ndlar/numucc/Samples.h"

#include "TFile.h"
#include "TTree.h"

#include <memory>
#include <string>
#include <vector>

using namespace sel::beam::ndlar::numucc;

int main(int argc, const char *argv[]) {

  std::unique_ptr<TFile> fin(TFile::Open(argv[1], "READ"));

  caf::StandardRecord *sr = nullptr;
  auto cafTr = fin->Get<TTree>("cafTree");
  cafTr->SetBranchAddress("rec", &sr);

  for (int i = 0; i < cafTr->GetEntries(); ++i) {
    cafTr->GetEntry(i);

    for (auto const &ixn : sr->common.ixn.dlp) { // using SPINE reco
      int sample = GetSample(ixn);

      if (!sample) { // was not selected
        continue;
      } else if (sample == 1) { // sample was CCInc but not CCNoPi
        //...
      } else if (sample >= 2) { // sample was CCNoPi
        //...
      }
    }
  }
}
