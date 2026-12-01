#pragma once

#include "duneanasel/common/Selection.h"

#include "duneanasel/nd/ndlar/numucc/inc/Cuts.h"

namespace sel::beam::ndlar::numucc::inc {

ana::Selection muon_sel{
    "NDLAr NuMuCC Inclusive Muon Selection",
    {ana::Selection::NamedCut(
         "Reconstructed vertex in FV",
         // wrapper lambda needed as a type hint while we keep around SRProxy
         // template methods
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
         }),
     ana::Selection::NamedCut("Has exactly one reconstructed primary muon",
                              [](caf::SRInteraction const &ixn) {
                                return ExactlyOnePrimaryMuon(ixn);
                              }),
     ana::Selection::NamedCut(
         "Primary muon track length",
         [](caf::SRInteraction const &ixn, double const &track_length_cm) {
           return MuonLengthCut(ixn, track_length_cm);
         },
         {"Muon Minimum Track Length [cm]",
          kCCIncMuon_Minimum_Track_Length_cm})}};

ana::Selection sel_SPINE_containment{
    muon_sel,
    "NDLAr CCNuMu Inclusive (SPINE containment)",
    {ana::Selection::NamedCut(
        "SPINE contained",
        [](caf::SRInteraction const &ixn, double const &wall_margin_cm) {
          return SPINEContained(ixn, wall_margin_cm);
        },
        {"Wall margin [cm]", kCCIncWallMargin_cm})}};

inline Sample ApplyInclusiveSelectionV1_SPINE(caf::SRInteraction const &ixn) {
  return sel_SPINE_containment(ixn) ? kInclusive : kRejected;
}

ana::Selection sel_geom_containment{
    muon_sel,
    "NDLAr CCNuMu Inclusive (Geom containment)",
    {ana::Selection::NamedCut(
        "Geom contained",
        [](caf::SRInteraction const &ixn, std::vector<double> const &margins) {
          return GeomContained(ixn, margins);
        },
        {{"Wall margin [cm]", kCCIncWallMargin_cm},
         {"Geom Containment Margin [cm]", kCCIncGeomContMargin_cm}})}};

inline Sample ApplyInclusiveSelectionV1_Geom(caf::SRInteraction const &ixn) {
  return sel_geom_containment(ixn) ? kInclusive : kRejected;
}

} // namespace sel::beam::ndlar::numucc::inc
