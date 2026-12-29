// repair of the raw INTT hit words of one server inside the decoder
// on per input: intt->SetBitShiftRepair(true);
#ifndef FUN4ALLRAW_INTTBITSHIFTREPAIR_H
#define FUN4ALLRAW_INTTBITSHIFTREPAIR_H

#include "InttBitShiftRules.h"

#include <array>
#include <bitset>
#include <cstddef>
#include <cstdint>
#include <deque>
#include <map>
#include <set>
#include <string>
#include <vector>

class InttBitShiftRepair
{
 public:
  static constexpr int NFEE = 14;

  // words[fee]: new words of half-ladder fee in, whole repaired strobes out
  void Process(std::vector<unsigned int> *words);
  // end of the data: gives back the held strobes
  void Flush(std::vector<unsigned int> *words);

  // off for runs with only a few filled bunches
  void SetRemoveRepeatedBco(const bool b) { m_remove_repeated_bco = b; }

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
    bool shift_done{false};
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

    // bit shift
    inttbitshift::StateTracker state;
    inttbitshift::HotFinder hot_channels;
    inttbitshift::RepeatFinder first_words;
    inttbitshift::RepeatedFphx repeated_shift;
    bool have_last_word{false};
    uint32_t last_word{0};

    // hits after the next strobe header
    std::vector<uint32_t> stay_words;
    uint64_t stay_bco{0};

    // repeated FPHX_BCO
    inttbitshift::RepeatedFphx repeated_remove;
  };

  struct Counters
  {
    long strobes{0};
    long bad_strobes{0};
    long words_in{0};
    long words_out{0};
    long shift_changed{0};
    long shift_no_partner{0};
    long shift_repeated{0};
    std::array<long, 5> carry_moved{};  // by rule 1-4
    long carry_restored{0};
    long removed_value{0};
    long removed_all{0};
  };

  using FphxMap = std::array<std::bitset<NFEE>, 128>;

  void read_strobes(HalfLadder &hl);
  void add_strobe(HalfLadder &hl, size_t begin, size_t end);
  void learn();
  void repair(std::vector<unsigned int> *words, bool end_of_data);

  void shift_ready_strobes(HalfLadder &hl, bool end_of_data);
  void fix_shift(HalfLadder &hl, size_t index, const std::vector<uint32_t> &next_words);
  static void update_state(HalfLadder &hl, const std::vector<uint32_t> &raw_words, const std::vector<uint32_t> &next_words);
  void shift_late_timing(Strobe &strobe, const std::vector<uint32_t> &next_words);
  void shift_early_timing(HalfLadder &hl, Strobe &strobe, Strobe *previous, bool first_word_repeated);

  void move_carryover(uint64_t bco);
  void move_words(HalfLadder &hl, Strobe &strobe, const inttbitshift::Context &context);

  void remove_repeated(HalfLadder &hl, Strobe &strobe);
  void release(HalfLadder &hl, std::vector<unsigned int> &out);

  uint64_t reached_bco(const HalfLadder &hl) const;
  uint64_t complete_bco() const;

  bool m_remove_repeated_bco{true};
  bool m_learned{false};
  std::set<uint64_t> m_learn_bcos;
  uint64_t m_max_bco{0};
  uint64_t m_carry_bco{0};
  std::map<uint64_t, FphxMap> m_fphx_maps;
  std::array<HalfLadder, NFEE> m_half_ladders;
  Counters m_counters;
};

#endif  // FUN4ALLRAW_INTTBITSHIFTREPAIR_H
