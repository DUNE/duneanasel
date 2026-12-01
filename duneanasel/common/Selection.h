#pragma once

#include "duneanaobj/StandardRecord/SRInteraction.h"

#include <functional>
#include <sstream>
#include <string>
#include <vector>

namespace ana {
// default initialisable list of cuts
struct Selection {
  struct NamedCut {
    std::string name;
    std::function<bool(caf::SRInteraction const &, std::vector<double> const &)>
        cut;
    std::vector<std::pair<std::string, double>> init_pvals;
    std::vector<double> pvals;

    NamedCut(std::string_view const &n,
             std::function<bool(caf::SRInteraction const &)> c)
        : name(n), cut([=](caf::SRInteraction const &ixn,
                           std::vector<double> const &v) { return c(ixn); }),
          init_pvals{}, pvals{} {}

    NamedCut(std::string_view const &n,
             std::function<bool(caf::SRInteraction const &, double const &)> c,
             std::pair<std::string, double> iv)
        : name(n),
          cut([=](caf::SRInteraction const &ixn, std::vector<double> const &v) {
            return c(ixn, v[0]);
          }),
          init_pvals(1, iv), pvals(1, iv.second) {}

    NamedCut(std::string_view const &n,
             std::function<bool(caf::SRInteraction const &,
                                std::vector<double> const &)>
                 c,
             std::vector<std::pair<std::string, double>> const &iv)
        : name(n), cut(c), init_pvals(iv), pvals(iv.size(), 0) {
      for (size_t i = 0; i < iv.size(); ++i) {
        pvals[i] = iv[i].second;
      }
    }

    void SetParameterValue(size_t p_i, double v) {
      // use at to get bounds checking
      pvals.at(p_i) = v;
    }
    void SetParameterValue(std::string const &pn, double v) {
      for (size_t iv_i = 0; iv_i < init_pvals.size(); ++iv_i) {
        if (init_pvals[iv_i].first == pn) {
          pvals[iv_i] = v;
        }
      }
      throw std::runtime_error(std::string("No parameter named: ") + pn +
                               " for cut: " + name);
    }
    bool operator()(caf::SRInteraction const &ixn) const {
      return cut(ixn, pvals);
    }
  };

  std::string name;
  std::vector<NamedCut> cuts;

  Selection(std::string const &n, std::vector<NamedCut> const &c)
      : name(n), cuts(c) {}

  // extension constructor
  Selection(Selection const &s, std::string const &n,
            std::vector<NamedCut> const &ec)
      : name(n), cuts(s.cuts) {
    for (auto const &c : ec) {
      cuts.push_back(c);
    }
  }

  void SetCutParameterValue(size_t c_i, size_t p_i, double v) {
    // use at to get bounds checking
    cuts.at(c_i).SetParameterValue(p_i, v);
  }
  void SetCutParameterValue(std::string const &cn, std::string const &pn,
                            double v) {
    for (size_t c_i = 0; c_i < cuts.size(); ++c_i) {
      if (cuts[c_i].name == cn) {
        cuts[c_i].SetParameterValue(pn, v);
      }
    }
    throw std::runtime_error(std::string("No cut named: ") + cn +
                             " for Selection: " + name);
  }

  /// @details always runs all cuts, so they must not assume anything about
  ///   about the event. If you want to run in order and short-circuit return
  ///   on the first failed cut, use PassesSelection. This allows you to write
  ///   'later' cuts that assume things without checking, e.g. that the event
  ///   has a primary muon track, because an earlier cut checked that.
  int CutFailBits(caf::SRInteraction const &ixn) const {
    int fail_bits = 0;
    for (int c_i = (cuts.size() - 1); c_i >= 0; --c_i) {
      fail_bits <<= 1;
      fail_bits += !cuts[c_i](ixn);
    }
    return fail_bits;
  }

  bool PassesSelection(caf::SRInteraction const &ixn) const {
    for (int c_i = 0; c_i < cuts.size(); ++c_i) {
      if (!cuts[c_i](ixn)) {
        return false;
      }
    }
    return true;
  }

  bool operator()(caf::SRInteraction const &ixn) const {
    return PassesSelection(ixn);
  }

  std::string CutReport(caf::SRInteraction const &ixn) const {
    int bits = CutFailBits(ixn);
    std::stringstream ss;
    ss << "Selection: " << name << std::endl;
    for (int c_i = 0; c_i < cuts.size(); ++c_i) {
      auto const &cut = cuts[c_i];
      ss << "  " << ((bits & (1 << c_i)) ? "-" : "+") << " " << cut.name << "(";
      for (int p_i = 0; p_i < cut.init_pvals.size(); ++p_i) {
        ss << cut.init_pvals[p_i].first << "=" << cut.pvals[p_i];
        if (p_i + 1 != cut.init_pvals.size()) {
          ss << ", ";
        }
      }
      ss << ")" << std::endl;
    }
    ss << "  cutfailmask: " << bits << std::endl;
    return ss.str();
  }
};
} // namespace ana
