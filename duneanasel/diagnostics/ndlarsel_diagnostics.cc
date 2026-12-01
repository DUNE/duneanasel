#include "duneanaobj/StandardRecord/StandardRecord.h"

#include "duneanasel/common/RecoTools.h"
#include "duneanasel/common/TruthTools.h"

#include "duneanasel/nd/ndlar/numucc/inc/Selections.h"
#include "duneanasel/nd/ndlar/numucc/nopi/Selections.h"
#include "duneanasel/nd/ndlar/numucc/nopi/TruthTools.h"

#include "duneanasel/diagnostics/SelectionDiagnostics.h"

#include "TFile.h"
#include "TTree.h"

#include <string>
#include <vector>

using namespace sel::beam::ndlar;

int main(int argc, const char *argv[]) {

  std::vector<int> nreco_matched(20);

  std::unique_ptr<TFile> fin(TFile::Open(argv[1], "READ"));

  caf::StandardRecord *sr = nullptr;
  auto cafTr = fin->Get<TTree>("cafTree");
  cafTr->SetBranchAddress("rec", &sr);

  ana::SelectionDiagnostics ccinc_diags(
      numucc::inc::sel_SPINE_containment,
      ana::TruthCategories, {0});

  std::vector<std::string> cc0pi_categs;
  for (int i = ana::numucc0pi::kNuMuCC0PiFV_ArgTarg;
       i < ana::numucc0pi::kNTypes; ++i) {
    cc0pi_categs.push_back(ana::numucc0pi::TruthInteractionTypeToString(i));
  }

  ana::SelectionDiagnostics cc0pi_diags(numucc::nopi::sel,
                                        cc0pi_categs, {0});

  auto indetfv = [](caf::SRVector3D const &xyz) -> bool {
    return geo::ndlar::PointInNDLArCroppedActiveVolume(xyz);
  };

  auto ixndetfv = [&](const caf::SRTrueInteraction *ixn) -> bool {
    return indetfv(ixn->vtx);
  };

  for (int i = 0; i < cafTr->GetEntries(); ++i) {
    cafTr->GetEntry(i);

    std::map<caf::SRTrueInteraction const *, int> truth_matches;

    for (size_t tj = 0; tj < sr->mc.nu.size(); ++tj) {
      auto const *tixn = &sr->mc.nu.at(tj);

      auto tcat = static_cast<int>(ana::GetTrueCategory(tixn, indetfv));
      ccinc_diags.ProcessTruth(tcat);

      cc0pi_diags.ProcessTruth(
          ana::numucc0pi::TruthInteractionChecker(tixn, ixndetfv));

      truth_matches[tixn] = 0;
    }

    auto const &ixns = ana::GetInteractions(*sr, ana::RecoBranch::kSPINE);

    for (size_t ij = 0; ij < ixns.size(); ++ij) {
      auto const &ixn = ixns.at(ij);

      auto const *tixn = ana::GetTrueInteraction(*sr, ixn);
      truth_matches[tixn]++;

      auto tcat = static_cast<int>(ana::GetTrueCategory(tixn, indetfv));
      ccinc_diags.ProcessReco(
          numucc::inc::sel_SPINE_containment.CutFailBits(ixn), tcat);

      std::cout << numucc::inc::sel_SPINE_containment.CutReport(ixn) << std::endl;

      cc0pi_diags.ProcessReco(
          numucc::nopi::sel.CutFailBits(ixn),
          ana::numucc0pi::TruthInteractionChecker(tixn, ixndetfv));
    }

    for (auto const &[_, n] : truth_matches) {
      if (n < nreco_matched.size()) {
        nreco_matched[n]++;
      } else {
        std::cout << "found truth interaction with " << n
                  << " matched reco objects" << std::endl;
      }
    }

    if (i && !(i % 100)) {
      std::cout << "processed " << i << "/" << cafTr->GetEntries()
                << " spills from the input." << std::endl;
    }
  }

  std::cout << ccinc_diags.Report() << std::endl;
  std::cout << cc0pi_diags.Report() << std::endl;

  for (int i = 0; i < nreco_matched.size(); ++i) {
    std::cout << nreco_matched[i] << " true interactions found with " << i
              << " matched reco objects." << std::endl;
  }
}
