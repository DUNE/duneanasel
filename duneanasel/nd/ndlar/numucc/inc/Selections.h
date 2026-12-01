#pragma once

#include "duneanasel/common/RecoTools.h"
#include "duneanasel/common/Selection.h"
#include "duneanasel/common/pdg.h"

#include "duneanasel/nd/ndlar/Geometry.h"

#include "duneanasel/nd/ndlar/numucc/Common.h"

#include "duneanasel/nd/ndlar/numucc/inc/Merge.h"

namespace sel::beam::ndlar::numucc {

constexpr double kCCIncGeomContMargin_cm = 5.;
constexpr double kCCIncWallMargin_cm = 5.;
constexpr double kCCIncMuon_Minimum_Track_Length_cm = 25.;

inline bool SPINEContained(caf::SRInteraction const &ixn,
                           double const &wall_margin_cm = kCCIncWallMargin_cm) {
  for (auto const &part : ixn.part.dlp) {
    if (!part.primary) {
      continue;
    }
    if (ana::IsPrimaryWithPDG(part, {ana::pdg::kMuon, ana::pdg::kAMuon})) {
      bool contained_start_escapes_downstream =
          PartcleStartContained(part, wall_margin_cm) &&
          PartcleEscapesDownstream(part, 0);
      if (part.contained || contained_start_escapes_downstream) {
        continue; // select this muon
      }
      return false;
    } else {
      if (!part.contained) {
        return false;
      }
    }
  }
  return true;
}

ana::Selection EvasInclusive_SPINE{
    "NDLAr CCNuMu Inclusive (SPINE containment)",
    {
        ana::Selection::NamedCut(
            "VtxInCombinedFV",
            sel::beam::ndlar::numuCC::VtxInCombinedFV<caf::SRInteraction>),
        ana::Selection::NamedCut(
            "ExactlyOnePrimaryMuon",
            sel::beam::ndlar::numuCC::ExactlyOnePrimaryMuon<
                caf::SRInteraction>),
        ana::Selection::NamedCut(
            "MuonLengthCut",
            sel::beam::ndlar::numuCC::MuonLengthCut<caf::SRInteraction>),
        ana::Selection::NamedCut(
            "SPINEContained",
            sel::beam::ndlar::numuCC::SPINEContained<caf::SRInteraction>),
    }};

ana::Selection Inclusive_SPINE{
    "NDLAr CCNuMu Inclusive (SPINE containment)",
    {ana::Selection::NamedCut("Reconstructed vertex in FV", VtxInCombinedFV,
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
                              HasOneRecoPrimaryMuon),
     ana::Selection::NamedCut("Primary muon track length",
                              RecoPrimaryMuonTrackIsLongEnough,
                              {"Muon Minimum Track Length [cm]",
                               kCCIncMuon_Minimum_Track_Length_cm}),
     ana::Selection::NamedCut("SPINE contained", SPINEContained,
                              {"Wall margin [cm]", kCCIncWallMargin_cm})}};

inline Sample ApplyInclusiveSelectionV1_SPINE(caf::SRInteraction const &ixn) {
  return Inclusive_SPINE(ixn) ? kInclusive : kRejected;
}

inline double DistanceToOuterWall(caf::SRVector3D const &xyz) {
  static auto const NDLArAABB = ::geo::ndlar::GetNDLArAABB();
  return NDLArAABB.DistanceToClosestAAWall(xyz);
}

inline bool GeomContained(caf::SRInteraction const &ixn,
                          std::vector<double> const &margins = {
                              kCCIncWallMargin_cm, kCCIncGeomContMargin_cm}) {
  for (auto const &part : ixn.part.dlp) {
    if (part.primary != 1) {
      continue;
    }
    if (ana::IsPrimaryWithPDG(part, {ana::pdg::kMuon, ana::pdg::kAMuon})) {
      if (!(PartcleStartContained(part, margins[0]) &&
            PartcleEscapesDownstream(part, 0))) {
        return false;
      }
    } else {
      if (std::isnan(part.end.x) || std::isinf(part.end.x)) {
        return false;
      }
      if (DistanceToOuterWall(part.end) < margins[1]) {
        return false;
      }
    }
  }
  return true;
}

ana::Selection Inclusive_Geom{
    "NDLAr CCNuMu Inclusive (Geom containment)",
    {ana::Selection::NamedCut("Reconstructed vertex in FV", VtxInCombinedFV,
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
                              HasOneRecoPrimaryMuon),
     ana::Selection::NamedCut("Primary muon track length",
                              RecoPrimaryMuonTrackIsLongEnough,
                              {"Muon Minimum Track Length [cm]",
                               kCCIncMuon_Minimum_Track_Length_cm}),
     ana::Selection::NamedCut(
         "Geom contained", GeomContained,
         {{"Wall margin [cm]", kCCIncWallMargin_cm},
          {"Geom Containment Margin [cm]", kCCIncGeomContMargin_cm}})}};

inline Sample ApplyInclusiveSelectionV1_Geom(caf::SRInteraction const &ixn) {
  return Inclusive_Geom(ixn) ? kInclusive : kRejected;
}
} // namespace sel::beam::ndlar::numucc
