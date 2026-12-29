#ifndef INTTREPAIR_INTTREPAIRRECO_H
#define INTTREPAIR_INTTREPAIRRECO_H

#include "InttStrobeRepair.h"

#include <fun4all/SubsysReco.h>

#include <array>
#include <cstdint>
#include <string>

class PHCompositeNode;

class InttRepairReco : public SubsysReco
{
 public:
  static const int NHL = 112;

  InttRepairReco(const std::string &name = "InttRepairReco");
  ~InttRepairReco() override = default;

  int process_event(PHCompositeNode *topNode) override;
  int End(PHCompositeNode *topNode) override;

  void SetDoStep1(const bool b) { m_do_step1 = b; }
  void SetDoStep2(const bool b) { m_do_step2 = b; }
  void SetDoStep3(const bool b) { m_do_step3 = b; }
  void SetLearnOnly(const bool b);
  int NLearned() const { return m_nlearned; }

 private:
  bool m_do_step1{true};
  bool m_do_step2{true};
  bool m_do_step3{true};
  bool m_learn{false};
  bool m_nonode_warned{false};
  int m_nlearned{0};
  long m_nevent{0};

  std::array<inttrepair::StateTracker, NHL> m_tracker;
  std::array<inttrepair::HotFinder, NHL> m_hot;
  std::array<inttrepair::RepeatFinder, NHL> m_repeat;
  std::array<inttrepair::RepeatedFphx, NHL> m_rfphx;
  std::array<uint64_t, NHL> m_word_bco{};
  std::array<uint64_t, NHL> m_pair_bco{};
  std::array<int, NHL> m_state{};
  std::array<int, NHL> m_first{};

  long m_nhit{0};
  long m_nunknown{0};
  long m_nretimed{0};
  long m_nedge{0};
  long m_nlost{0};
  long m_nmoved{0};
  long m_nrestored{0};
  std::array<long, 5> m_nrule{};
  long m_nrm_value{0};
  long m_nrm_all{0};
  std::array<long, NHL> m_ev_rep{};
  std::array<long, NHL> m_ev_all{};
  std::array<std::array<long, 128>, NHL> m_ev_value{};
};

#endif
