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
  auto cafTr = fin->Get<TTree>("cafTree");
  caf::StandardRecordProxy srp(cafTr, "rec");

  for (int i = 0; i < cafTr->GetEntries(); ++i) {
    cafTr->LoadTree(i);

    for (auto const &ixn : srp.common.ixn.dlp) { // using SPINE reco

      bool passes_common = VtxInCombinedFV(ixn) && ExactlyOnePrimaryMuon(ixn);

      bool passes_inc =
          passes_common && inc::MuonLengthCut(ixn) && inc::SPINEContained(ixn);

      bool passes_nopi = passes_common && nopi::NoShowersInteractions(ixn) &&
                         nopi::PrimMuMinTrackLength(ixn) &&
                         nopi::ProducesZeroPions(ixn) &&
                         nopi::Nu_muCCContained(ixn);

      //..
    }
  }
}
