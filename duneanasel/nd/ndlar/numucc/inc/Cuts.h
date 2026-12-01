#pragma once

#include "duneanasel/common/RecoTools.h"
#include "duneanasel/common/pdg.h"

#include "duneanasel/nd/ndlar/Geometry.h"

#include "duneanasel/nd/ndlar/numucc/Common.h"

namespace sel::beam::ndlar::numucc::inc {

constexpr double kCCIncGeomContMargin_cm = 5.;
constexpr double kCCIncWallMargin_cm = 5.;
constexpr double kCCIncMuon_Minimum_Track_Length_cm = 25.;

template <typename T, typename C = Proxyable_t<caf::SRInteraction, T>>
inline bool MuonLengthCut(
    T const &ixn,
    double const &min_track_length = kCCIncMuon_Minimum_Track_Length_cm) {
  return RecoPrimaryMuonTrackIsLongEnough(ixn, min_track_length);
}

template <typename T, typename C = Proxyable_t<caf::SRInteraction, T>>
inline bool SPINEContained(T const &ixn,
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

inline double DistanceToOuterWall(caf::SRVector3D const &xyz) {
  static auto const NDLArAABB = ::geo::ndlar::GetNDLArAABB();
  return NDLArAABB.DistanceToClosestAAWall(xyz);
}

template <typename T, typename C = Proxyable_t<caf::SRInteraction, T>>
inline bool GeomContained(T const &ixn,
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

} // namespace sel::beam::ndlar::numucc::inc
