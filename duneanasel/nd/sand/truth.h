#ifndef TRUTH_H
#define TRUTH_H

#include "geometry.h"

bool inFrontMagnet(const caf::SRTrueInteractionProxy* trueint){
  auto nu_vtx = NDHallToSANDCoordinates(trueint->vtx);

  // auto radius = sqrt(std::pow(nu_vtx.y, 2) + std::pow(nu_vtx.z, 2));

  if (std::abs(nu_vtx.x) < 169 && std::abs(nu_vtx.y) < 200) {
    return true;
  }

  return false;
}

// fiducial cut for the front ECAL:
// considering the center of SAND, we get a region with 2.0 < r < 2.3 m
// and z < 0.910 (which actually is z < 23 m in global NDHall coordinates)
bool inFrontECAL(const caf::SRTrueInteractionProxy* trueint){
  auto nu_vtx = NDHallToSANDCoordinates(trueint->vtx);
  auto radius = sqrt(std::pow(nu_vtx.y, 2) + std::pow(nu_vtx.z, 2));

  auto z_cut_glob = 2300.0; // cm
  auto z_cut_loc = z_cut_glob - 2391.0;

  if (radius < 230 && radius > 200 && nu_vtx.z < z_cut_loc && std::abs(nu_vtx.x) < 169) {
    return true;
  }

  return false;
}

bool inSANDInnerVol(const caf::SRTrueInteractionProxy* trueint){
  auto nu_vtx = NDHallToSANDCoordinates(trueint->vtx);
  auto radius = sqrt(std::pow(nu_vtx.y, 2) + std::pow(nu_vtx.z, 2));

  if (radius < 190 && std::abs(nu_vtx.x) < 159) {
    return true;
  }

  return false;
}

bool inSANDFV(const caf::SRTrueInteractionProxy* trueint){
  return inSANDInnerVol(trueint) || inFrontECAL(trueint);
}

int isNuMuCC(const caf::SRTrueInteractionProxy* trueint)
{
  return abs(trueint->pdg) == 14 && trueint->iscc;
}

#endif