// repair of the raw INTT words of one server inside the decoder, steps of InttStrobeRepair.h
// on per input: intt->SetStrobeRepair(true);
#ifndef FUN4ALLRAW_INTTSTROBEREPAIRRAW_H
#define FUN4ALLRAW_INTTSTROBEREPAIRRAW_H

#include "InttStrobeRepair.h"

#include <array>
#include <bitset>
#include <cstddef>
#include <cstdint>
#include <deque>
#include <map>
#include <set>
#include <string>
#include <vector>

class InttStrobeRepairRaw
{
 public:
  static constexpr int NFEE = 14;

  // words[fee]: new words of half-ladder fee in, whole repaired strobes out
  void Process(std::vector<unsigned int> *words);
  // end of the data: gives back the held strobes
  void Flush(std::vector<unsigned int> *words);

  // off for runs with only a few filled bunches
  void SetDoStep3(const bool b) { m_do_step3 = b; }

  void Print(const std::string &name) const;

 private:
  static constexpr uint64_t STROBE = 120;
  static constexpr size_t LEARN_STROBES = 300;
  static constexpr uint64_t WAIT_STROBES = 10;
  static constexpr uint64_t MAX_LAG_STROBES = 40;

  struct Strobe
  {
    uint64_t bco{0};
    uint32_t event_counter{0};
    std::vector<uint32_t> raw_words;  // hit words as read
    std::vector<uint32_t> words;      // hit words after steps 1 and 2
    std::vector<char> hot;            // for each of words: 1 for a busy channel
    bool learned{false};
    bool step1_done{false};
    bool complete{false};
  };

  struct HalfLadder
  {
    std::vector<uint32_t> buffer;
    std::vector<uint32_t> bad_strobes;  // strobes with a bad BCO
    std::deque<Strobe> strobes;

    bool active{false};
    uint64_t last_bco{0};
    uint64_t last_raw_bco{0};
    uint64_t rollover{0};

    // step 1
    inttrepair::StateTracker state;
    inttrepair::HotFinder hot_channels;
    inttrepair::RepeatFinder first_words;
    inttrepair::RepeatedFphx repeated_step1;
    bool have_last_word{false};
    uint32_t last_word{0};

    // step 2
    std::vector<uint32_t> stay_words;
    uint64_t stay_bco{0};

    // step 3
    inttrepair::RepeatedFphx repeated_step3;
  };

  struct Counters
  {
    long strobes{0};
    long bad_strobes{0};
    long words_in{0};
    long words_out{0};
    long step1_changed{0};
    long step1_no_partner{0};
    long step1_repeated{0};
    std::array<long, 5> step2_moved{};  // by rule 1-4
    long step2_restored{0};
    long step3_value{0};
    long step3_all{0};
  };

  using FphxMap = std::array<std::bitset<NFEE>, 128>;

  void read_strobes(HalfLadder &hl);
  void add_strobe(HalfLadder &hl, size_t begin, size_t end);
  void learn();
  void repair(std::vector<unsigned int> *words, bool end_of_data);

  void step1_ready_strobes(HalfLadder &hl, bool end_of_data);
  void step1(HalfLadder &hl, size_t index, const std::vector<uint32_t> &next_words);
  static void update_state(HalfLadder &hl, const std::vector<uint32_t> &raw_words, const std::vector<uint32_t> &next_words);
  void step1_late_timing(Strobe &strobe, const std::vector<uint32_t> &next_words);
  void step1_early_timing(HalfLadder &hl, Strobe &strobe, Strobe *previous, bool first_word_repeated);

  void step2(uint64_t bco);
  void move_words(HalfLadder &hl, Strobe &strobe, const inttrepair::Context &context);

  void step3(HalfLadder &hl, Strobe &strobe);
  void release(HalfLadder &hl, std::vector<unsigned int> &out);

  uint64_t reached_bco(const HalfLadder &hl) const;
  uint64_t complete_bco() const;

  bool m_do_step3{true};
  bool m_learned{false};
  std::set<uint64_t> m_learn_bcos;
  uint64_t m_max_bco{0};
  uint64_t m_step2_bco{0};
  std::map<uint64_t, FphxMap> m_fphx_maps;
  std::array<HalfLadder, NFEE> m_half_ladders;
  Counters m_counters;
};

#endif  // FUN4ALLRAW_INTTSTROBEREPAIRRAW_H
