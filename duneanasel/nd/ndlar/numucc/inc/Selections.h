#pragma once

#include "duneanasel/common/Selection.h"

#include "duneanasel/nd/ndlar/numucc/inc/Cuts.h"

#include "duneanasel/nd/ndlar/numucc/Selections.h"

namespace sel::beam::ndlar::numucc::inc {

ana::Selection muon_sel{
    "NDLAr NuMuCC Inclusive Muon Selection",
    {sel::beam::ndlar::numucc::VtxInCombinedFVCut,
     sel::beam::ndlar::numucc::ExactlyOnePrimaryMuonCut,
     ana::Selection::NamedCut(
         "PrimMuTrackLen",
         [](caf::SRInteraction const &ixn, double const &track_length_cm) {
           return MuonLengthCut(ixn, track_length_cm);
         },
         {"Muon Minimum Track Length [cm]",
          kCCIncMuon_Minimum_Track_Length_cm})}};

ana::Selection sel_SPINE_containment{
    muon_sel,
    "NDLAr CCNuMu Inclusive (SPINE containment)",
    {ana::Selection::NamedCut(
        "SPINEcontained",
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
        "Geomcontained",
        [](caf::SRInteraction const &ixn, std::vector<double> const &margins) {
          return GeomContained(ixn, margins);
        },
        {{"Wall margin [cm]", kCCIncWallMargin_cm},
         {"Geom Containment Margin [cm]", kCCIncGeomContMargin_cm}})}};

inline Sample ApplyInclusiveSelectionV1_Geom(caf::SRInteraction const &ixn) {
  return sel_geom_containment(ixn) ? kInclusive : kRejected;
}

} // namespace sel::beam::ndlar::numucc::inc
