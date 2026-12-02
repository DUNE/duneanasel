#pragma once

#include "duneanasel/common/RecoTools.h"
#include "duneanasel/common/Selection.h"
#include "duneanasel/common/pdg.h"

#include "duneanasel/nd/ndlar/Geometry.h"

#include "duneanasel/nd/ndlar/numucc/Selections.h"

#include "duneanasel/nd/ndlar/numucc/nopi/Cuts.h"

#include <limits>

namespace sel::beam::ndlar::numucc::nopi {

ana::Selection sel{
    "NDLAr CCNuMu 0Pi",
    {sel::beam::ndlar::numucc::VtxInCombinedFVCut,
     sel::beam::ndlar::numucc::ExactlyOnePrimaryMuonCut,
     ana::Selection::NamedCut(
         "PrimMuTrackLen",
         [](caf::SRInteraction const &ixn, double const &track_length_cm) {
           return PrimMuMinTrackLength(ixn, track_length_cm);
         },
         {"Muon Minimum Track Length [cm]",
          kCCnopiMuon_Minimum_Track_Length_cm}),

     ana::Selection::NamedCut("NoShowers",
                              [](caf::SRInteraction const &ixn) {
                                return NoShowersInteractions(ixn);
                              }),
     ana::Selection::NamedCut(
         "NoRecoPi",
         [](caf::SRInteraction const &ixn) { return ProducesZeroPions(ixn); }),
     ana::Selection::NamedCut(
         "NonMuTracksCont",
         [](caf::SRInteraction const &ixn, const double &containment_crop) {
           return NonPrimaryNonMuonTracksContained(ixn, containment_crop);
         },
         {"Containment Crop [cm]", kCCnopiContainment_crop_cm}),
     ana::Selection::NamedCut(
         "PrimMuCont",
         [](caf::SRInteraction const &ixn, const double &containment_crop) {
           return PrimaryMuonContained(ixn, containment_crop);
         },
         {"Containment Crop [cm]", kCCnopiContainment_crop_cm})}};

inline Sample Apply0PiSelection(caf::SRInteraction const &ixn) {
  return sel(ixn) ? kNoPi : kRejected;
}

} // namespace sel::beam::ndlar::numucc::nopi
