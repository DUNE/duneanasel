#include "duneanaobj/StandardRecord/StandardRecord.h"

#include "duneanasel/nd/ndlar/numucc/inc/Selections.h"
#include "duneanasel/nd/ndlar/numucc/nopi/Selections.h"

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
      auto ccnopi_sample = nopi::Apply0PiSelection(ixn);

      if (ccnopi_sample != kRejected) { // passes nopi
        //...
      }

      auto ccinc_sample = inc::ApplyInclusiveSelectionV1_SPINE(ixn);
      if (ccinc_sample != kRejected) { // passes ccinc
        //...
      }
    }

    for (auto const &ixn : sr->common.ixn.dlp) { // using SPINE reco
      auto cut_fail_bits = inc::sel_SPINE_containment.CutFailBits(ixn);

      bool passes_selection = !cut_fail_bits;

      bool fails_cut_1 = (cut_fail_bits & 1);
      bool fails_cut_2 = ((cut_fail_bits >> 1) & 1);
      //...

      // Printout report of event, cuts, and any variable threshold parameters
      inc::sel_SPINE_containment.CutReport(ixn);
    }
  }
}
