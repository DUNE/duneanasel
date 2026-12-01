#pragma once

#include "duneanasel/nd/ndlar/numucc/Constants.h"

namespace sel::beam::ndlar::numucc {

enum Sample { kRejected = 0, kInclusive, k0Pi };

inline bool VtxInCombinedFV(caf::SRInteraction const &ixn,
                            std::vector<double> const &crops = {
                                kNDLAr_Crop_X_Hi_cm, kNDLAr_Crop_X_Lo_cm,
                                kNDLAr_Crop_Y_Hi_cm, kNDLAr_Crop_Y_Lo_cm,
                                kNDLAr_Crop_Z_Hi_cm, kNDLAr_Crop_Z_Lo_cm,
                                kTPC_Crop_cm}) {

  bool test = geo::ndlar::PointInCroppedLArVolume(ixn.vtx, crops[0], crops[1],
                                                  crops[2], crops[3], crops[4],
                                                  crops[5], crops[6]);
  // std::cout << "new: VtxInCombinedFV(" << ixn.vtx.x << ", " << ixn.vtx.y
  //           << ", " << ixn.vtx.z << ") = " << test << std::endl;

  return geo::ndlar::PointInCroppedLArVolume(ixn.vtx, crops[0], crops[1],
                                             crops[2], crops[3], crops[4],
                                             crops[5], crops[6]);
}

inline bool HasOneRecoPrimaryMuon(caf::SRInteraction const &ixn) {
  return ana::CountPrimariesWithPDG(ixn, {ana::pdg::kMuon, ana::pdg::kAMuon},
                                    ana::RecoBranch::kSPINE) == 1;
}

inline bool
RecoPrimaryMuonTrackIsLongEnough(caf::SRInteraction const &ixn,
                                 double const &min_track_length_cm) {
  auto prim_muon = ana::GetFirstPrimaryWithPDG(
      ixn, {ana::pdg::kMuon, ana::pdg::kAMuon}, ana::RecoBranch::kSPINE);
  if (!prim_muon) {
    return false;
  }

  return ana::ParticleLength_cm(*prim_muon) > min_track_length_cm;
}

inline bool PartcleStartContained(caf::SRRecoParticle const &part,
                                  double uniform_crop_cm) {

  static auto const NDLArAABB = geo::ndlar::GetNDLArAABB();
  static auto const wall_crop = geo::ndlar::MakeUniformCrop(uniform_crop_cm);

  return NDLArAABB.CroppedContains(part.start, wall_crop);
}

inline bool PartcleEscapesDownstream(caf::SRRecoParticle const &p,
                                     double uniform_crop_cm) {

  static auto const NDLArAABB = geo::ndlar::GetNDLArAABB();
  // makes the end of the z box 1km downstream
  static auto const no_z_hi_crop =
      geo::ndlar::AABBCrop{uniform_crop_cm, uniform_crop_cm, uniform_crop_cm,
                           uniform_crop_cm, uniform_crop_cm, -1E5};

  return NDLArAABB.CroppedContains(p.end, no_z_hi_crop);
}

} // namespace sel::beam::ndlar::numucc
