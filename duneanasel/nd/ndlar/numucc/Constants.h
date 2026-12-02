#pragma once

namespace sel::beam::ndlar::numucc {

enum Sample { kRejected = 0, kInclusive, kNoPi };

//LP: Add TN reference when available

constexpr double kNDLAr_Crop_X_Lo_cm = 10.;
constexpr double kNDLAr_Crop_X_Hi_cm = 10.;
constexpr double kNDLAr_Crop_Y_Lo_cm = 10.;
constexpr double kNDLAr_Crop_Y_Hi_cm = 10.;
constexpr double kNDLAr_Crop_Z_Lo_cm = 40.;
constexpr double kNDLAr_Crop_Z_Hi_cm = 20.;

constexpr double kTPC_Crop_cm = 2.;

} // namespace sel::beam::ndlar::numucc
