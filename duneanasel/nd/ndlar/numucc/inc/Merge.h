// ND-LAr geometry helper functions
// Adapted from Frddie Vosper's geometry header

#pragma once

#include <algorithm>
#include <cmath>

#include "duneanasel/common/RecoTools.h"


#include <array>
#include <cmath>
#include <vector>

namespace ana {
template <typename T, typename C = Proxyable_t<caf::SRRecoParticle, T>>
inline double ParticleLength(T const &part) {
  return ParticleLength_cm(part);
}
} // namespace ana

namespace sel{
    namespace beam{
        namespace ndlar{
            namespace geo{

                // TPC dimensions [cm] from yaml
                constexpr double TPC_DX = 46.788;
                constexpr double TPC_DY = 297.6;
                constexpr double TPC_DZ = 95.232;

                constexpr double HALF_DX = TPC_DX / 2.;
                constexpr double HALF_DY = TPC_DY / 2.;
                constexpr double HALF_DZ = TPC_DZ / 2.;

                // Outer boundaries [cm] (active volume)
                // constexpr double NDLArXLo = -276.2885 - HALF_DX;
                //LP MODIFIED: Updated to correct XLo
                constexpr double NDLArXLo = -323.7115 - HALF_DX;
                constexpr double NDLArXHi = 323.7115 + HALF_DX;
                constexpr double NDLArYLo = -66.8713 - HALF_DY;
                constexpr double NDLArYHi = -66.8713 + HALF_DY;
                constexpr double NDLArZLo = 465.7559 - HALF_DZ;
                constexpr double NDLArZHi = 865.7559 + HALF_DZ;

                // Individual TPC box
                struct Box{
                    double x_min, x_max;
                    double y_min, y_max;
                    double z_min, z_max;

                    bool Contains(double x, double y, double z) const {
                        return (x >= x_min && x <= x_max &&
                                y >= y_min && y <= y_max &&
                                z >= z_min && z <= z_max);
                    }
                };

                // centre positions of all 70 TPCs [cm] {x, y, z}
                inline const std::vector<std::array<double,3>> TPCCentres = {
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
                    { -76.2885, -66.8713, 465.7559}, {-123.7115, -66.8713, 465.7559},
                    { -76.2885, -66.8713, 565.7559}, {-123.7115, -66.8713, 565.7559},
                    { -76.2885, -66.8713, 665.7559}, {-123.7115, -66.8713, 665.7559},
                    { -76.2885, -66.8713, 765.7559}, {-123.7115, -66.8713, 765.7559},
                    { -76.2885, -66.8713, 865.7559}, {-123.7115, -66.8713, 865.7559},
                    {  23.7115, -66.8713, 465.7559}, { -23.7115, -66.8713, 465.7559},
                    {  23.7115, -66.8713, 565.7559}, { -23.7115, -66.8713, 565.7559},
                    {  23.7115, -66.8713, 665.7559}, { -23.7115, -66.8713, 665.7559},
                    {  23.7115, -66.8713, 765.7559}, { -23.7115, -66.8713, 765.7559},
                    {  23.7115, -66.8713, 865.7559}, { -23.7115, -66.8713, 865.7559},
                    { 123.7115, -66.8713, 465.7559}, {  76.2885, -66.8713, 465.7559},
                    { 123.7115, -66.8713, 565.7559}, {  76.2885, -66.8713, 565.7559},
                    { 123.7115, -66.8713, 665.7559}, {  76.2885, -66.8713, 665.7559},
                    { 123.7115, -66.8713, 765.7559}, {  76.2885, -66.8713, 765.7559},
                    { 123.7115, -66.8713, 865.7559}, {  76.2885, -66.8713, 865.7559},
                    { 223.7115, -66.8713, 465.7559}, { 176.2885, -66.8713, 465.7559},
                    { 223.7115, -66.8713, 565.7559}, { 176.2885, -66.8713, 565.7559},
                    { 223.7115, -66.8713, 665.7559}, { 176.2885, -66.8713, 665.7559},
                    { 223.7115, -66.8713, 765.7559}, { 176.2885, -66.8713, 765.7559},
                    { 223.7115, -66.8713, 865.7559}, { 176.2885, -66.8713, 865.7559},
                    { 323.7115, -66.8713, 465.7559}, { 276.2885, -66.8713, 465.7559},
                    { 323.7115, -66.8713, 565.7559}, { 276.2885, -66.8713, 565.7559},
                    { 323.7115, -66.8713, 665.7559}, { 276.2885, -66.8713, 665.7559},
                    { 323.7115, -66.8713, 765.7559}, { 276.2885, -66.8713, 765.7559},
                    { 323.7115, -66.8713, 865.7559}, { 276.2885, -66.8713, 865.7559},
                };

                // TPC boxes with per-face margin
                inline std::vector<Box> GetTPCBoxes(double margin_x = 0., double margin_y = 0., double margin_z = 0.) {
                    std::vector<Box> boxes;
                    boxes.reserve(TPCCentres.size());
                    for (auto const &c : TPCCentres) {
                        boxes.push_back({c[0] - HALF_DX + margin_x,
                                         c[0] + HALF_DX - margin_x,
                                         c[1] - HALF_DY + margin_y,
                                         c[1] + HALF_DY - margin_y,
                                         c[2] - HALF_DZ + margin_z,
                                         c[2] + HALF_DZ - margin_z});
                    }
                    return boxes;
                }

                // can add a margin to outer active volume
                inline bool IsInOuterAV(double x, double y, double z,
                                        double mx_hi = 0., double mx_lo = 0.,
                                        double my_hi = 0., double my_lo = 0.,
                                        double mz_hi = 0., double mz_lo = 0.) {
                    // std::cout << "  x: " << x << " > " << NDLArXLo << " + " << mx_lo << ": " << (x > NDLArXLo + mx_lo) << std::endl;
                    // std::cout << "  x: " << x << " < " << NDLArXHi << " + " << mx_hi << ": " << (x < NDLArXHi + mx_hi) << std::endl;
                    // std::cout << "  y: " << y << " > " << NDLArYLo << " + " << my_lo << ": " << (y > NDLArYLo + my_lo) << std::endl;
                    // std::cout << "  y: " << y << " < " << NDLArYHi << " + " << my_hi << ": " << (y < NDLArYHi + my_hi) << std::endl;
                    // std::cout << "  z: " << z << " > " << NDLArZLo << " + " << mz_lo << ": " << (z > NDLArZLo + mz_lo) << std::endl;
                    // std::cout << "  z: " << z << " < " << NDLArZHi << " + " << mz_hi << ": " << (z < NDLArZHi + mz_hi) << std::endl;

                    return (x > NDLArXLo + mx_lo && x < NDLArXHi - mx_hi &&
                            y > NDLArYLo + my_lo && y < NDLArYHi - my_hi &&
                            z > NDLArZLo + mz_lo && z < NDLArZHi - mz_hi);
                }

                inline bool IsInAnyTPC(double x, double y, double z,
                                       double margin_x = 0., double margin_y = 0.,
                                       double margin_z =0.) {
                    for (auto const &box : GetTPCBoxes(margin_x, margin_y, margin_z)) {
                        if (box.Contains(x, y, z)) return true;
                    }
                    return false;
                }

                inline bool IsInCombinedFV(double x, double y, double z,
                                           double o_mx_hi, double o_mx_lo,
                                           double o_my_hi, double o_my_lo,
                                           double o_mz_hi, double o_mz_lo,
                                           double box_margin) {
                  // std::cout << "merge: IsInOuterAV: " << IsInOuterAV(x, y, z,
                  //                    o_mx_hi, o_mx_lo,
                  //                    o_my_hi, o_my_lo,
                  //                    o_mz_hi, o_mz_lo) << ", IsInAnyTPC: " << IsInAnyTPC(x, y, z, box_margin, box_margin, box_margin) << std::endl;
                    if (!IsInOuterAV(x, y, z,
                                     o_mx_hi, o_mx_lo,
                                     o_my_hi, o_my_lo,
                                     o_mz_hi, o_mz_lo)) return false;
                    return IsInAnyTPC(x, y, z, box_margin, box_margin, box_margin);
                }

            } // geo
        } // ndlar
    } // beam
} // sel


// The selection in this file was originally developed by Eva Sabater; what
// follows is a transcription from the original CAFAna code.
//
// This numu CC inclusive selection header extends Selections.h
// Uses NDLArGeometry.h adapted from Freddi Vosper's version

namespace sel{
    namespace beam{

        namespace ndlar{

            enum Sample {
                kRejected = 0,
                kNuMuCCLikeContained,
                kNuECCLikeContained,
                kNuMuCCInclusive
            };

            // previous ND-LAr geometry definitions
            // AV outer boundaries [cm]
            constexpr double NDLArXLo = -346.9;
            constexpr double NDLArXHi = 346.9;
            constexpr double NDLArYLo = -215.5;
            constexpr double NDLArYHi = 81.7;
            constexpr double NDLArZLo = 418.2;
            constexpr double NDLArZHi = 913.3;

            // functions form Selections.h
            template <typename T, typename C = Proxyable_t<caf::SRInteraction, T>>
            inline bool IntHasParticles(T const &nd_int) {
                if (nd_int.part.dlp.empty()) return false;
                return true;
            }

            template <typename T, typename C = Proxyable_t<caf::SRInteraction, T>>
            inline bool LongestPrimTrackLengthCut(T const &nd_int) {
                auto plong = ana::GetLongestParticle(nd_int);
                if (!plong) return false;
                return ana::ParticleLength(*plong) > 0.1;
            }

            template <typename T, typename C = Proxyable_t<caf::SRInteraction, T>>
            inline bool InFV(T const &nd_int) {
                float x = nd_int.vtx.x;
                if ((x <= (NDLArXLo + 25)) || (x >= (NDLArXHi - 25))) return false;
                float y = nd_int.vtx.y;
                if ((y <= (NDLArYLo + 25)) || (y >= (NDLArYHi - 25))) return false;
                float z = nd_int.vtx.z;
                if ((z <= (NDLArZLo + 25)) || (z >= (NDLArZHi - 25))) return false;
                return true;
            }

            template <typename T, typename C = Proxyable_t<caf::SRInteraction, T>>
            inline bool AllPrimaryParticlesContained(T const &nd_int) {
                for (auto const &p : nd_int.part.dlp)
                    if ((p.primary == 1) && (p.contained != 1)) return false;
                return true;
            }

            template <typename T, typename C = Proxyable_t<caf::SRInteraction, T>>
            inline bool ParticlesNDLArContainedMuonsEscapeDownstream(T const &nd_int) {
                for (auto const &p : nd_int.part.dlp) {
                    bool contained    = (p.contained == 1);
                    bool isPrimaryMuon = (p.pdg == 13 && p.primary == 1);
                    bool escapesToTMS  = false;
                    if (isPrimaryMuon) {
                    escapesToTMS =
                        (p.end.x < (NDLArXHi - 25)) && (p.end.x > (NDLArXLo + 25)) &&
                        (p.end.y < (NDLArYHi - 25)) && (p.end.y > (NDLArYLo + 25)) &&
                        (p.end.z > (NDLArZLo + 25));
                    }
                    if (!contained && !escapesToTMS) return false;
                }
                return true;
            }

            template <typename T, typename C = Proxyable_t<caf::SRInteraction, T>>
            inline bool HasParticleWithReconstructedPID(T const &nd_int, int pid) {
                for (auto const &p : nd_int.part.dlp)
                    if ((p.primary == 1) && (p.pdg == pid)) return true;
                return false;
            }

            namespace numode{
                template <typename T, typename C = Proxyable_t<caf::SRInteraction, T>>
                inline bool NuMuCCLikeContained(T const &nd_int) {
                    if (!InFV(nd_int) || !AllPrimaryParticlesContained(nd_int)) return false;
                    auto plong = ana::GetLongestParticle(nd_int);
                    if (!plong || (plong->pdg != 13)) return false;
                    return true;
                }

                template <typename T, typename C = Proxyable_t<caf::SRInteraction, T>>
                inline bool NuMuCCLike(T const &nd_int) {
                    for (auto const &p : nd_int.part.dlp)
                        if (p.primary == 1 && p.pdg == 13) return true;
                    return false;
                }

                template <typename T, typename C = Proxyable_t<caf::SRInteraction, T>>
                inline bool NuECCLikeContained(T const &nd_int) {
                    if (!InFV(nd_int) || !AllPrimaryParticlesContained(nd_int) ||
                        !HasParticleWithReconstructedPID(nd_int, 11)) return false;
                    return true;
                }

                template <typename T, typename C = Proxyable_t<caf::SRInteraction, T>>
                inline sel::beam::ndlar::Sample ApplySelectionV0(T const &fd_int) {
                    if (!sel::beam::ndlar::InFV(fd_int)) return sel::beam::ndlar::kRejected;
                    if (sel::beam::ndlar::numode::NuMuCCLikeContained(fd_int))
                        return sel::beam::ndlar::kNuMuCCLikeContained;
                    else if (sel::beam::ndlar::numode::NuECCLikeContained(fd_int))
                        return sel::beam::ndlar::kNuECCLikeContained;
                    return sel::beam::ndlar::kRejected;
                }

                template <typename T, typename C = Proxyable_t<caf::SRInteraction, T>>
                inline sel::beam::ndlar::Sample ApplySelectionV0p1(T const &nd_int) {
                    if (!sel::beam::ndlar::IntHasParticles(nd_int) ||
                        !sel::beam::ndlar::LongestPrimTrackLengthCut(nd_int) ||
                        !sel::beam::ndlar::InFV(nd_int) ||
                        !sel::beam::ndlar::ParticlesNDLArContainedMuonsEscapeDownstream(nd_int))
                        return sel::beam::ndlar::kRejected;
                    if (sel::beam::ndlar::numode::NuMuCCLike(nd_int))
                        return sel::beam::ndlar::kNuMuCCLikeContained;
                    else if (sel::beam::ndlar::numode::NuECCLikeContained(nd_int))
                        return sel::beam::ndlar::kNuECCLikeContained;
                    return sel::beam::ndlar::kRejected;
                }

            } // numode

            // numu CC inclusive selection
            namespace numuCC{

                // gemoetrical boundaries in [cm]
                // values come from FV study done by Freddie
                constexpr double kFV_OX_Hi = 10.;
                constexpr double kFV_OX_Lo = 10.;
                constexpr double kFV_OY_Hi = 10.;
                constexpr double kFV_OY_Lo = 10.;
                constexpr double kFV_OZ_Hi = 20.;
                constexpr double kFV_OZ_Lo = 40.;
                constexpr double kFV_Box =  2.;
                constexpr double kMuonMinLen = 25.;
                constexpr double kGeomContMargin =  5.;
                constexpr double kWallMargin =  5.;

                template <typename T, typename C = Proxyable_t<caf::SRRecoParticle, T>>
                inline double ParticleLen(T const &p) {
                    if (std::isnan(p.start.x) || std::isinf(p.start.x) ||
                        std::isnan(p.end.x)   || std::isinf(p.end.x))   return -1.;
                    if (std::isnan(p.start.y) || std::isinf(p.start.y) ||
                        std::isnan(p.end.y)   || std::isinf(p.end.y))   return -1.;
                    if (std::isnan(p.start.z) || std::isinf(p.start.z) ||
                        std::isnan(p.end.z)   || std::isinf(p.end.z))   return -1.;
                    return std::hypot(p.end.x - p.start.x,
                                    p.end.y - p.start.y,
                                    p.end.z - p.start.z);
                }

                inline double DistToOuterWall(double x, double y, double z) {
                    double dx = std::min(x - geo::NDLArXLo, geo::NDLArXHi - x);
                    double dy = std::min(y - geo::NDLArYLo, geo::NDLArYHi - y);
                    double dz = std::min(z - geo::NDLArZLo, geo::NDLArZHi - z);
                    return std::min({dx, dy, dz});
                }

                template <typename T, typename C = Proxyable_t<caf::SRInteraction, T>>
                inline bool VtxInCombinedFV(T const &nd_int) {

                  bool test = geo::IsInCombinedFV(nd_int.vtx.x, nd_int.vtx.y, nd_int.vtx.z,
                                                kFV_OX_Hi, kFV_OX_Lo,
                                                kFV_OY_Hi, kFV_OY_Lo,
                                                kFV_OZ_Hi, kFV_OZ_Lo,
                                                kFV_Box);
                  // std::cout << "merge: VtxInCombinedFV(" << nd_int.vtx.x << ", " << nd_int.vtx.y << ", " << nd_int.vtx.z << ") = " << test << std::endl;


                    return geo::IsInCombinedFV(nd_int.vtx.x, nd_int.vtx.y, nd_int.vtx.z,
                                                kFV_OX_Hi, kFV_OX_Lo,
                                                kFV_OY_Hi, kFV_OY_Lo,
                                                kFV_OZ_Hi, kFV_OZ_Lo,
                                                kFV_Box);
                }

                template <typename T, typename C = Proxyable_t<caf::SRRecoParticle, T>>
                inline bool IsPrimaryMuon(T const &p) {
                    return (p.primary == 1) && (p.pdg == 13 || p.pdg == -13);
                }

                template <typename T, typename C = Proxyable_t<caf::SRInteraction, T>>
                inline bool ExactlyOnePrimaryMuon(T const &nd_int) {
                    int n = 0;
                    for (auto const &p : nd_int.part.dlp)
                        if (IsPrimaryMuon(p)) ++n;
                    return n == 1;
                }

                template <typename T, typename C = Proxyable_t<caf::SRInteraction, T>>
                inline bool MuonLengthCut(T const &nd_int) {
                    for (auto const &p : nd_int.part.dlp)
                        if (IsPrimaryMuon(p) && ParticleLen(p) >= kMuonMinLen) return true;
                    return false;
                }

                template <typename T, typename C = Proxyable_t<caf::SRRecoParticle, T>>
                inline bool MuonEscapesDownstream(T const &p) {
                    if (!(p.start.x > geo::NDLArXLo + kWallMargin &&
                        p.start.x < geo::NDLArXHi - kWallMargin &&
                        p.start.y > geo::NDLArYLo + kWallMargin &&
                        p.start.y < geo::NDLArYHi - kWallMargin &&
                        p.start.z > geo::NDLArZLo + kWallMargin &&
                        p.start.z < geo::NDLArZHi - kWallMargin)) return false;
                    return (p.end.x > geo::NDLArXLo && p.end.x < geo::NDLArXHi &&
                            p.end.y > geo::NDLArYLo && p.end.y < geo::NDLArYHi &&
                            p.end.z > geo::NDLArZLo);
                }

                template <typename T, typename C = Proxyable_t<caf::SRInteraction, T>>
                inline bool SPINEContained(T const &nd_int) {
                    for (auto const &p : nd_int.part.dlp) {
                        if (p.primary != 1) continue;
                        if (IsPrimaryMuon(p)) {
                            if (p.contained != 1 && !MuonEscapesDownstream(p)) return false;
                        } else {
                            if (p.contained != 1) return false;
                        }
                    }
                    return true;
                }

                // preliminary geomatrical containment
                template <typename T, typename C = Proxyable_t<caf::SRInteraction, T>>
                inline bool GeomContained(T const &nd_int) {
                    for (auto const &p : nd_int.part.dlp) {
                        if (p.primary != 1) continue;
                        if (IsPrimaryMuon(p)) {
                            if (!MuonEscapesDownstream(p)) return false;
                        } else {
                            if (std::isnan(p.end.x) || std::isinf(p.end.x)) return false;
                            if (DistToOuterWall(p.end.x, p.end.y, p.end.z) < kGeomContMargin)
                                return false;
                        }
                    }
                    return true;
                }

                // selection using SPINE containment
                template <typename T, typename C = Proxyable_t<caf::SRInteraction, T>>
                inline sel::beam::ndlar::Sample ApplySelectionV1_SPINE(T const &nd_int) {
                    if (!VtxInCombinedFV(nd_int))       return sel::beam::ndlar::kRejected;
                    if (!ExactlyOnePrimaryMuon(nd_int)) return sel::beam::ndlar::kRejected;
                    if (!MuonLengthCut(nd_int))         return sel::beam::ndlar::kRejected;
                    if (!SPINEContained(nd_int))        return sel::beam::ndlar::kRejected;
                    return sel::beam::ndlar::kNuMuCCInclusive;
                }

                // selection using distance to wall (geometry) containment
                template <typename T, typename C = Proxyable_t<caf::SRInteraction, T>>
                inline sel::beam::ndlar::Sample ApplySelectionV1_Geom(T const &nd_int) {
                    if (!VtxInCombinedFV(nd_int))       return sel::beam::ndlar::kRejected;
                    if (!ExactlyOnePrimaryMuon(nd_int)) return sel::beam::ndlar::kRejected;
                    if (!MuonLengthCut(nd_int))         return sel::beam::ndlar::kRejected;
                    if (!GeomContained(nd_int))         return sel::beam::ndlar::kRejected;
                    return sel::beam::ndlar::kNuMuCCInclusive;
                }
            } //numuCC
        } // ndlar
    } // beam
} // sel
