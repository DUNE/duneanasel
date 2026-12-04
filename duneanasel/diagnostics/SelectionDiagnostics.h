#pragma once

#include "duneanasel/common/Selection.h"

#include <sstream>
#include <string>
#include <vector>

namespace ana {

struct SelectionDiagnostics {
  struct CutCategoryTally {
    std::string name;
    std::vector<int> Fail;
    std::vector<int> UniqueFail;
  };

  std::string name;
  std::vector<std::string> truth_category_names;
  std::vector<int> sig_cats;
  std::vector<int> truth_category_events;
  std::vector<int> reco_category_events;
  std::vector<int> sel_category_events;
  std::vector<CutCategoryTally> cut_diagnostics;

  SelectionDiagnostics(Selection const &s,
                       std::vector<std::string> const &tcat_names,
                       std::vector<int> const &scats)
      : name(s.name), truth_category_names(tcat_names), sig_cats(scats),
        truth_category_events(tcat_names.size(), 0),
        reco_category_events(tcat_names.size(), 0),
        sel_category_events(tcat_names.size(), 0),
        cut_diagnostics(s.cuts.size()) {
    for (size_t c_i = 0; c_i < s.cuts.size(); ++c_i) {
      cut_diagnostics[c_i].name = s.cuts[c_i].name;
      cut_diagnostics[c_i].Fail = std::vector<int>(tcat_names.size(), 0);
      cut_diagnostics[c_i].UniqueFail = std::vector<int>(tcat_names.size(), 0);
    }
  }

  void ProcessTruth(int truth_category) {
    truth_category_events[truth_category]++;
  }

  void ProcessReco(int fail_bits, int truth_category) {
    for (size_t c_i = 0; c_i < cut_diagnostics.size(); ++c_i) {
      bool fail = fail_bits & (1 << c_i);
      bool fail_unique = fail && !(fail_bits ^ (1 << c_i));

      cut_diagnostics[c_i].Fail[truth_category] += fail;
      cut_diagnostics[c_i].UniqueFail[truth_category] += fail_unique;
    }
    reco_category_events[truth_category]++;
    sel_category_events[truth_category] += !fail_bits;
  }

  std::string Report() const {

    double nsigsel = 0, nbkgsel = 0, nsigtrue = 0, nsel = 0;
    for (size_t tc = 0; tc < truth_category_names.size(); ++tc) {
      bool issig =
          std::find(sig_cats.begin(), sig_cats.end(), tc) != sig_cats.end();
      if (issig) {
        nsigsel += sel_category_events[tc];
        nsigtrue += truth_category_events[tc];
      } else {
        nbkgsel += sel_category_events[tc];
      }
      nsel += sel_category_events[tc];
    }

    auto crop_string = [](std::string s, size_t mlen) {
      s = s.substr(0, mlen);
      return std::string(mlen, ' ').replace(0, s.size(), s);
    };

    int cut_name_width = 20;
    int category_width = 20;

    std::stringstream ss;
    ss << "Selection: " << name << std::endl;
    ss << "  NSelected: " << nsel << ", NSignalSelected: " << nsigsel
       << ", NSignal: " << nsigtrue << std::endl;
    ss << "  Efficiency: NSignalSelected/NSignal = " << std::setprecision(3)
       << ((nsigsel / nsigtrue) * 100.) << "%, Purity: NSignalSelected/NSelected = "
       << std::setprecision(3) << ((nsigsel / nsel) * 100.) << "%" << std::endl;

    for (size_t tcr = 0; tcr < truth_category_names.size(); tcr += 5) {

      std::stringstream ss1, ss2, ss3;
      ss1 << std::string(cut_name_width + 2, ' ') << "|";
      ss2 << std::string(cut_name_width + 2, ' ') << "|";
      ss3 << std::string(cut_name_width + 2, ' ') << "|";
      for (size_t tc = tcr; tc < std::min(tcr + 5, truth_category_names.size());
           ++tc) {
        ss1 << crop_string(truth_category_names[tc], category_width) << "|";
        ss2 << crop_string(std::string("Tru:") +
                               std::to_string(truth_category_events[tc]) +
                               std::string(" Rec:") +
                               std::to_string(reco_category_events[tc]),
                           category_width)
            << "|";
        ss3 << crop_string(std::string("Sel:") +
                               std::to_string(sel_category_events[tc]),
                           category_width)
            << "|";
      }
      ss << ss1.str() << std::endl;
      ss << ss2.str() << std::endl;
      ss << ss3.str() << std::endl;
      ss << std::string(category_width + 2 + 5 * (category_width + 1), '-')
         << std::endl;

      for (int c_i = 0; c_i < cut_diagnostics.size(); ++c_i) {

        std::string cutname =
            crop_string(cut_diagnostics[c_i].name, cut_name_width);
        ss << " " << cutname << " |";

        for (size_t tc = tcr;
             tc < std::min(tcr + 5, truth_category_names.size()); ++tc) {
          std::stringstream ssc;
          ssc << "F: "
              << crop_string(std::to_string(cut_diagnostics[c_i].Fail[tc]), 6)
              << " UF: "
              << crop_string(
                     std::to_string(cut_diagnostics[c_i].UniqueFail[tc]), 6);
          ss << crop_string(ssc.str(), category_width) << "|";
        }
        ss << std::endl;
      }
      ss << std::string(category_width + 2 + 5 * (category_width + 1), '-')
         << std::endl;
    }
    return ss.str();
  }
};

} // namespace ana
