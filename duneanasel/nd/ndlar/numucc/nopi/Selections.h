#pragma once

#include "duneanasel/common/RecoTools.h"
#include "duneanasel/common/Selection.h"
#include "duneanasel/common/pdg.h"

#include "duneanasel/nd/ndlar/Geometry.h"

#include "duneanasel/nd/ndlar/numucc/Common.h"

#include "duneanasel/nd/ndlar/numucc/nopi/Cuts.h"

#include <limits>

namespace sel::beam::ndlar::numucc::nopi {

ana::Selection sel{
    "NDLAr CCNuMu 0Pi",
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
           return PrimMuMinTrackLength(ixn, track_length_cm);
         },
         {"Muon Minimum Track Length [cm]",
          kCCnopiMuon_Minimum_Track_Length_cm}),

     ana::Selection::NamedCut("Has no reconstructed showers",
                              [](caf::SRInteraction const &ixn) {
                                return NoShowersInteractions(ixn);
                              }),
     ana::Selection::NamedCut(
         "Has no reconstructed charged pions",
         [](caf::SRInteraction const &ixn) { return ProducesZeroPions(ixn); }),
     ana::Selection::NamedCut(
         "Non primary muon tracks contained",
         [](caf::SRInteraction const &ixn, const double &containment_crop) {
           return NonPrimaryNonMuonTracksContained(ixn, containment_crop);
         },
         {"Containment Crop [cm]", kCCnopiContainment_crop_cm}),
     ana::Selection::NamedCut(
         "primary muon contained",
         [](caf::SRInteraction const &ixn, const double &containment_crop) {
           return PrimaryMuonContained(ixn, containment_crop);
         },
         {"Containment Crop [cm]", kCCnopiContainment_crop_cm})}};

inline Sample Apply0PiSelection(caf::SRInteraction const &ixn) {
  return sel(ixn) ? kNoPi : kRejected;
}

} // namespace sel::beam::ndlar::numucc::nopi
