// InttRepairReco: repairs the raw INTT hits of the streaming DSTs (INTTRAWHIT_0..7) before the INTT hit unpacking.
//   step 1: puts the timing part of each hit word back to its chip/channel part
//   step 2: moves hits written after the next strobe header back to their strobe
//   step 3: removes the hits at a repeated FPHX_BCO, or all hits of the half-ladder if the others are not good
// The rules are in InttStrobeRepair.h. The state of each half-ladder is followed event by event.
// Learning pass (SetLearnOnly(true)): the events only find the first state of each half-ladder and
// are not written. SetLearnOnly(false) keeps these states. The macro then reads the same events
// again from the start, so no event is lost.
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
  static const int NHL = 112;  // half-ladders: 8 servers x 14 FELIX channels

  InttRepairReco(const std::string &name = "InttRepairReco");
  ~InttRepairReco() override = default;

  int process_event(PHCompositeNode *topNode) override;
  int End(PHCompositeNode *topNode) override;

  void SetDoStep1(const bool b) { m_do_step1 = b; }
  void SetDoStep2(const bool b) { m_do_step2 = b; }
  void SetDoStep3(const bool b) { m_do_step3 = b; }
  void SetLearnOnly(const bool b);
  int NLearned() const { return m_nlearned; }  // events seen in the learning pass

 private:
  bool m_do_step1{true};
  bool m_do_step2{true};
  bool m_do_step3{true};
  bool m_learn{false};
  bool m_nonode_warned{false};
  int m_nlearned{0};
  long m_nevent{0};  // repaired events

  std::array<inttrepair::StateTracker, NHL> m_tracker;
  std::array<inttrepair::HotFinder, NHL> m_hot;
  std::array<inttrepair::RepeatFinder, NHL> m_repeat;
  std::array<inttrepair::RepeatedFphx, NHL> m_rfphx;
  std::array<uint64_t, NHL> m_word_bco{};  // step 3: last strobe whose hit words were counted
  std::array<uint64_t, NHL> m_pair_bco{};  // step 3: last strobe whose pairs were counted
  std::array<int, NHL> m_state{};  // state at the last event, 9 = not known yet
  std::array<int, NHL> m_first{};  // first state found in the learning pass, 9 = not found

  // counters of the repaired events, for the summary at the end
  long m_nhit{0};
  long m_nunknown{0};  // hits of half-ladders whose state is not known yet
  long m_nretimed{0};  // step 1: FPHX_BCO or strobe changed
  long m_nedge{0};     // step 1: dropped, the timing part is outside the event
  long m_nlost{0};     // step 1: dropped, repeated old chip/channel part
  long m_nmoved{0};    // step 2: moved to the strobe before
  long m_nrestored{0};  // step 2: of these, FPHX_BCO restored
  std::array<long, 5> m_nrule{};  // step 2: moved hits by rule 1..4
  long m_nrm_value{0};  // step 3: removed, at the repeated FPHX_BCO
  long m_nrm_all{0};    // step 3: removed with all hits of the half-ladder
  std::array<long, NHL> m_ev_rep{};  // step 3: events with a repeated FPHX_BCO
  std::array<long, NHL> m_ev_all{};  // step 3: events with all hits of the half-ladder removed
  std::array<std::array<long, 128>, NHL> m_ev_value{};  // step 3: events per repeated FPHX_BCO value
};

#endif
