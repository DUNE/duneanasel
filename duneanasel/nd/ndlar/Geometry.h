#pragma once

#include "duneanasel/common/AABB.h"

#include "Math/Point3D.h"

#include <vector>

namespace geo {

namespace ndlar {

// LP: Add provenance info for these (which YAML file?)
const double TPC_DX = 46.788;
const double TPC_DY = 297.6;
const double TPC_DZ = 95.232;

const double HALF_DX = TPC_DX / 2.0;
const double HALF_DY = TPC_DY / 2.0;
const double HALF_DZ = TPC_DZ / 2.0;

const double NDLArXLo = -323.7115 - HALF_DX;
const double NDLArXHi = 323.7115 + HALF_DX;
const double NDLArYLo = -66.8713 - HALF_DY;
const double NDLArYHi = -66.8713 + HALF_DY;
const double NDLArZLo = 465.7559 - HALF_DZ;
const double NDLArZHi = 865.7559 + HALF_DZ;

// Center positions of all 70 TPCs [X, Y, Z]
inline const std::vector<std::vector<double>> TPC_CENTERS = {
    {-276.2885, -66.8713, 465.7559}, {-323.7115, -66.8713, 465.7559},
    {-276.2885, -66.8713, 565.7559}, {-323.7115, -66.8713, 565.7559},
    {-276.2885, -66.8713, 665.7559}, {-323.7115, -66.8713, 665.7559},
    {-276.2885, -66.8713, 765.7559}, {-323.7115, -66.8713, 765.7559},
    {-276.2885, -66.8713, 865.7559}, {-323.7115, -66.8713, 865.7559},
    {-176.2885, -66.8713, 465.7559}, {-223.7115, -66.8713, 465.7559},
    {-176.2885, -66.8713, 565.7559}, {-223.7115, -66.8713, 565.7559},
    {-176.2885, -66.8713, 665.7559}, {-223.7115, -66.8713, 665.7559},
    {-176.2885, -66.8713, 765.7559}, {-223.7115, -66.8713, 765.7559},
    {-176.2885, -66.8713, 865.7559}, {-223.7115, -66.8713, 865.7559},
    {-76.2885, -66.8713, 465.7559},  {-123.7115, -66.8713, 465.7559},
    {-76.2885, -66.8713, 565.7559},  {-123.7115, -66.8713, 565.7559},
    {-76.2885, -66.8713, 665.7559},  {-123.7115, -66.8713, 665.7559},
    {-76.2885, -66.8713, 765.7559},  {-123.7115, -66.8713, 765.7559},
    {-76.2885, -66.8713, 865.7559},  {-123.7115, -66.8713, 865.7559},
    {23.7115, -66.8713, 465.7559},   {-23.7115, -66.8713, 465.7559},
    {23.7115, -66.8713, 565.7559},   {-23.7115, -66.8713, 565.7559},
    {23.7115, -66.8713, 665.7559},   {-23.7115, -66.8713, 665.7559},
    {23.7115, -66.8713, 765.7559},   {-23.7115, -66.8713, 765.7559},
    {23.7115, -66.8713, 865.7559},   {-23.7115, -66.8713, 865.7559},
    {123.7115, -66.8713, 465.7559},  {76.2885, -66.8713, 465.7559},
    {123.7115, -66.8713, 565.7559},  {76.2885, -66.8713, 565.7559},
    {123.7115, -66.8713, 665.7559},  {76.2885, -66.8713, 665.7559},
    {123.7115, -66.8713, 765.7559},  {76.2885, -66.8713, 765.7559},
    {123.7115, -66.8713, 865.7559},  {76.2885, -66.8713, 865.7559},
    {223.7115, -66.8713, 465.7559},  {176.2885, -66.8713, 465.7559},
    {223.7115, -66.8713, 565.7559},  {176.2885, -66.8713, 565.7559},
    {223.7115, -66.8713, 665.7559},  {176.2885, -66.8713, 665.7559},
    {223.7115, -66.8713, 765.7559},  {176.2885, -66.8713, 765.7559},
    {223.7115, -66.8713, 865.7559},  {176.2885, -66.8713, 865.7559},
    {323.7115, -66.8713, 465.7559},  {276.2885, -66.8713, 465.7559},
    {323.7115, -66.8713, 565.7559},  {276.2885, -66.8713, 565.7559},
    {323.7115, -66.8713, 665.7559},  {276.2885, -66.8713, 665.7559},
    {323.7115, -66.8713, 765.7559},  {276.2885, -66.8713, 765.7559},
    {323.7115, -66.8713, 865.7559},  {276.2885, -66.8713, 865.7559}};

inline auto GetTPCAABBs() {
  std::vector<AABB> tpcs;

  for (const auto &center : TPC_CENTERS) {
    tpcs.push_back(
        AABB{{center[0] - HALF_DX, center[1] - HALF_DY, center[2] - HALF_DZ},
             {center[0] + HALF_DX, center[1] + HALF_DY, center[2] + HALF_DZ}});
  }
  return tpcs;
}

inline auto GetNDLArAABB() {
  return AABB{{NDLArXLo, NDLArYLo, NDLArZLo}, {NDLArXHi, NDLArYHi, NDLArZHi}};
}

/// %brief Checks if a point is inside the cropped active volume box
inline bool
PointInNDLArCroppedActiveVolume(caf::SRVector3D const &xyz,
                                std::array<double, 2> const &x_crops = {0, 0},
                                std::array<double, 2> const &y_crops = {0, 0},
                                std::array<double, 2> const &z_crops = {0, 0}) {
  static auto const NDLArAABB = GetNDLArAABB();

  return NDLArAABB.CroppedContains(xyz, AABBCrop{{x_crops[0], x_crops[1]},
                                                 {y_crops[0], y_crops[1]},
                                                 {z_crops[0], z_crops[1]}});
}

/// %brief Checks if a point is inside any TPC volume with crops
inline bool PointInTPCCroppedVolume(caf::SRVector3D const &xyz,
                                    double const &x_crop = 0.0,
                                    double const &y_crop = 0.0,
                                    double const &z_crop = 0.0) {
  static auto const TPCAABBs = GetTPCAABBs();

  for (const auto &tpc : TPCAABBs) {
    if (tpc.CroppedContains(
            xyz,
            AABBCrop{{x_crop, x_crop}, {y_crop, y_crop}, {z_crop, z_crop}})) {
      return true;
    }
  }
  return false;
}

/// %brief Checks if a point is inside the union of the cropped active and
/// individual TPC volumes
inline bool PointInCroppedLArVolume(caf::SRVector3D const &xyz,
                                    std::array<double, 2> const &x_crops,
                                    std::array<double, 2> const &y_crops,
                                    std::array<double, 2> const &z_crops,
                                    double const &TPC_crop) {

  return PointInNDLArCroppedActiveVolume(xyz, x_crops, y_crops, z_crops) &&
         PointInTPCCroppedVolume(xyz, TPC_crop, TPC_crop, TPC_crop);
}

#ifdef duneanasel_SRProxy_available
inline bool PointInCroppedLArVolume(caf::SRVector3DProxy const &xyz,
                                    std::array<double, 2> const &x_crops,
                                    std::array<double, 2> const &y_crops,
                                    std::array<double, 2> const &z_crops,
                                    double const &TPC_crop) {

  return PointInCroppedLArVolume(caf::SRVector3D{xyz.x, xyz.y, xyz.z}, x_crops,
                                 y_crops, z_crops, TPC_crop);
}
#endif

} // namespace ndlar
} // namespace geo
