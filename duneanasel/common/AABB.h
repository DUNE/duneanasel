#pragma once

#include "duneanasel/common/type_traits.h"

#include "duneanaobj/StandardRecord/SRVector3D.h"

#include "Math/Point3D.h"

namespace geo {

struct AABBCrop {
  struct Crop {
    double low, high;
  };
  Crop x, y, z;
};

AABBCrop MakeUniformCrop(double const &c) {
  return AABBCrop{{c, c}, {c, c}, {c, c}};
}

struct AABB {
  ROOT::Math::XYZPoint low_corner, high_corner;

  bool CroppedContains(double const &x, double const &y, double const &z,
                       AABBCrop const &crop) const {
    return ((x > (low_corner.x() + crop.x.low)) &&
            (x <= (high_corner.x() - crop.x.high)) &&
            (y > (low_corner.y() + crop.y.low)) &&
            (y <= (high_corner.y() - crop.y.high)) &&
            (z > (low_corner.z() + crop.z.low)) &&
            (z <= (high_corner.z() - crop.z.high)));
  }

  bool CroppedContains(ROOT::Math::XYZPoint const &xyz,
                       AABBCrop const &crop) const {
    return CroppedContains(xyz.x(), xyz.y(), xyz.z(), crop);
  }

  bool CroppedContains(caf::SRVector3D const &xyz, AABBCrop const &crop) const {
    return CroppedContains(xyz.x, xyz.y, xyz.z, crop);
  }

#ifdef duneanasel_SRProxy_available
  bool CroppedContains(caf::SRVector3DProxy const &xyz,
                       AABBCrop const &crop) const {
    return CroppedContains(xyz.x, xyz.y, xyz.z, crop);
  }
#endif

  bool Contains(double const &x, double const &y, double const &z) const {
    return ((x > low_corner.x()) && (x <= high_corner.x()) &&
            (y > low_corner.y()) && (y <= high_corner.y()) &&
            (z > low_corner.z()) && (z <= high_corner.z()));
  }

  bool Contains(ROOT::Math::XYZPoint const &xyz) const {
    return Contains(xyz.x(), xyz.y(), xyz.z());
  }

  bool Contains(caf::SRVector3D const &xyz) const {
    return Contains(xyz.x, xyz.y, xyz.z);
  }

  double DistanceToClosestAAWall(double const &x, double const &y,
                                 double const &z) const {
    return std::min({
        x - low_corner.x(),
        high_corner.x() - x,
        y - low_corner.y(),
        high_corner.y() - y,
        z - low_corner.z(),
        high_corner.z() - z,
    });
  }

  bool DistanceToClosestAAWall(ROOT::Math::XYZPoint const &xyz) const {
    return DistanceToClosestAAWall(xyz.x(), xyz.y(), xyz.z());
  }

  bool DistanceToClosestAAWall(caf::SRVector3D const &xyz) const {
    return DistanceToClosestAAWall(xyz.x, xyz.y, xyz.z);
  }
};

} // namespace geo
