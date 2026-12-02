#pragma once

#include "duneanasel/common/Selection.h"
#include "duneanasel/common/pdg.h"

#include "duneanasel/nd/ndlar/numucc/Selections.h"

namespace sel::beam::ndlar::numucc {

ana::Selection::NamedCut VtxInCombinedFVCut(
    "VtxInCombinedFV",
    // wrapper lambda needed as a type hint while we keep
    // around SRProxy template methods
    [](caf::SRInteraction const &ixn, std::vector<double> const &crops) {
      return VtxInCombinedFV(ixn, crops);
    },
    {
        {"NDLAr Crop X Hi [cm]", kNDLAr_Crop_X_Hi_cm},
        {"NDLAr Crop X Lo [cm]", kNDLAr_Crop_X_Lo_cm},
        {"NDLAr Crop Y Hi [cm]", kNDLAr_Crop_Y_Hi_cm},
        {"NDLAr Crop Y Lo [cm]", kNDLAr_Crop_Y_Lo_cm},
        {"NDLAr Crop Z Hi [cm]", kNDLAr_Crop_Z_Hi_cm},
        {"NDLAr Crop Z Lo [cm]", kNDLAr_Crop_Z_Lo_cm},
        {"TPC Crop [cm]", kTPC_Crop_cm},
    });

ana::Selection::NamedCut
    ExactlyOnePrimaryMuonCut("1RecoPrimMu", [](caf::SRInteraction const &ixn) {
      return ExactlyOnePrimaryMuon(ixn);
    });

} // namespace sel::beam::ndlar::numucc
