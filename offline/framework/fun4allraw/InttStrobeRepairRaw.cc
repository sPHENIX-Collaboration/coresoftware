#include "InttStrobeRepairRaw.h"

#include <algorithm>
#include <iostream>
#include <iterator>
#include <limits>
#include <utility>

namespace
{
  constexpr uint32_t HEADER_MASK = 0xff00ffffU;
  constexpr uint32_t HEADER = 0xad00cadeU;
  constexpr uint32_t FOOTER = 0xcafeff80U;
  constexpr uint64_t BCO_ROLLOVER = 1ULL << 40U;
  // A strobe this far after the latest strobe of the server, or this far before the latest strobe of its
  // half-ladder, has a bad BCO (seen: 0xfb00000001 in run 79516).
  constexpr uint64_t BAD_BCO_JUMP = 1ULL << 24U;

  bool is_header(const uint32_t word) { return (word & HEADER_MASK) == HEADER; }

  // the BCO in the header and the BCO word, as in intt_pool::calcBCO
  uint64_t decode_bco(const uint32_t header, const uint32_t bco_word)
  {
    const uint64_t high = (header >> 16U) & 0xffU;
    const uint64_t middle = bco_word & 0xffffU;
    const uint64_t low = bco_word >> 16U;
    return (high << 32U) | (middle << 16U) | low;
  }
  uint32_t make_header(const uint64_t bco) { return HEADER | (uint32_t) (((bco >> 32U) & 0xffU) << 16U); }
  uint32_t make_bco_word(const uint64_t bco) { return (uint32_t) (((bco & 0xffffU) << 16U) | ((bco >> 16U) & 0xffffU)); }

  uint32_t join(const uint32_t channel_word, const uint32_t timing_word)
  {
    return (channel_word & inttrepair::MASK_C) | (timing_word & inttrepair::MASK_T);
  }

  // the last strobe with this BCO, nullptr if there is none
  template <class Strobes>
  auto *find_strobe(Strobes &strobes, const uint64_t bco)
  {
    auto it = std::upper_bound(strobes.begin(), strobes.end(), bco, [](const uint64_t b, const auto &strobe) { return b < strobe.bco; });
    const bool found = it != strobes.begin() && std::prev(it)->bco == bco;
    return found ? &*std::prev(it) : nullptr;
  }

  // the last strobe with hit words before strobes[index], nullptr if there is none
  template <class Strobes>
  auto *previous_strobe(Strobes &strobes, const size_t index)
  {
    const auto end = std::make_reverse_iterator(strobes.begin() + (long) index);
    const auto it = std::find_if(end, strobes.rend(), [](const auto &strobe) { return !strobe.raw_words.empty(); });
    return it != strobes.rend() ? &*it : nullptr;
  }

  // the first two hit words after strobes[index], up to last_bco
  template <class Strobes>
  std::vector<uint32_t> two_words_after(const Strobes &strobes, const size_t index, const uint64_t last_bco)
  {
    std::vector<uint32_t> next_words;
    for (size_t i = index + 1; i < strobes.size() && strobes[i].bco <= last_bco; i++)
    {
      for (const uint32_t word : strobes[i].raw_words)
      {
        next_words.push_back(word);
        if (next_words.size() == 2)
        {
          return next_words;
        }
      }
    }
    return next_words;
  }
}  // namespace

void InttStrobeRepairRaw::Process(std::vector<unsigned int> *words)
{
  for (int fee = 0; fee < NFEE; fee++)
  {
    HalfLadder &hl = m_half_ladders[fee];
    hl.buffer.insert(hl.buffer.end(), words[fee].begin(), words[fee].end());
    words[fee].clear();
    read_strobes(hl);
  }
  if (!m_learned)
  {
    if (m_learn_bcos.size() < LEARN_STROBES)
    {
      return;
    }
    learn();
  }
  repair(words, false);
}

void InttStrobeRepairRaw::Flush(std::vector<unsigned int> *words)
{
  if (!m_learned)
  {
    learn();
  }
  repair(words, true);
}

// Take the whole strobes out of the buffer: header, BCO word, event counter word, hit words, and a footer
// or the next header. Words outside a strobe are dropped, as the decoder does before the first header.
void InttStrobeRepairRaw::read_strobes(HalfLadder &hl)
{
  const std::vector<uint32_t> &buffer = hl.buffer;
  size_t pos = 0;
  while (pos < buffer.size())
  {
    if (!is_header(buffer[pos]))
    {
      pos++;
      continue;
    }
    size_t end = pos + 3;
    while (end < buffer.size() && buffer[end] != FOOTER && !is_header(buffer[end]))
    {
      end++;
    }
    if (end >= buffer.size())
    {
      break;  // the rest of this strobe comes later
    }
    add_strobe(hl, pos, end);
    pos = (buffer[end] == FOOTER) ? end + 1 : end;
  }
  hl.buffer.erase(hl.buffer.begin(), hl.buffer.begin() + (long) pos);
}

// add the strobe with its header at buffer[begin] and its last hit word before buffer[end]
void InttStrobeRepairRaw::add_strobe(HalfLadder &hl, const size_t begin, const size_t end)
{
  const auto header = hl.buffer.begin() + (long) begin;
  const auto last = hl.buffer.begin() + (long) end;
  const uint64_t raw_bco = decode_bco(header[0], header[1]);
  uint64_t rollover = hl.rollover;
  if (hl.active && raw_bco + BCO_ROLLOVER / 2 < hl.last_raw_bco)
  {
    rollover += BCO_ROLLOVER;
  }
  const uint64_t bco = raw_bco + rollover;

  const bool too_high = m_max_bco > 0 && bco > m_max_bco + BAD_BCO_JUMP;
  const bool too_low = hl.active && bco + BAD_BCO_JUMP < hl.last_bco;
  if (too_high || too_low)
  {
    hl.bad_strobes.insert(hl.bad_strobes.end(), header, last);
    hl.bad_strobes.push_back(FOOTER);
    m_counters.bad_strobes++;
    return;
  }

  hl.active = true;
  hl.rollover = rollover;
  hl.last_raw_bco = raw_bco;
  hl.last_bco = std::max(hl.last_bco, bco);
  m_max_bco = std::max(m_max_bco, bco);
  if (!m_learned)
  {
    m_learn_bcos.insert(bco);
  }

  Strobe strobe;
  strobe.bco = bco;
  strobe.event_counter = header[2];
  strobe.raw_words.assign(header + 3, last);
  m_counters.strobes++;
  m_counters.words_in += (long) strobe.raw_words.size();
  hl.strobes.push_back(std::move(strobe));
}

// Find the first state of each half-ladder with the held strobes, and count the repeated FPHX_BCO on them.
// Only the first LEARN_STROBES strobes are used: the result does not depend on the size of the decoder calls.
void InttStrobeRepairRaw::learn()
{
  uint64_t last_bco = std::numeric_limits<uint64_t>::max();
  if (m_learn_bcos.size() >= LEARN_STROBES)
  {
    last_bco = *std::next(m_learn_bcos.begin(), LEARN_STROBES - 1);
  }
  for (HalfLadder &hl : m_half_ladders)
  {
    std::vector<uint32_t> hit_words;
    for (Strobe &strobe : hl.strobes)
    {
      if (strobe.bco > last_bco)
      {
        break;
      }
      strobe.learned = true;
      hl.repeated_step1.add_strobe(strobe.raw_words);
      hl.repeated_step3.add_strobe(strobe.raw_words);
      hit_words.insert(hit_words.end(), strobe.raw_words.begin(), strobe.raw_words.end());
    }
    inttrepair::StateTracker first_state;
    for (const inttrepair::Pair &pair : inttrepair::find_pairs(hit_words, hl.repeated_step1.value()))
    {
      first_state.add(pair);
      if (first_state.known())
      {
        hl.state.set_state(first_state.state());
        break;
      }
    }
  }
  m_learned = true;
  m_learn_bcos.clear();
}

// all steps for the held strobes that are ready; at the end of the data for all held strobes
void InttStrobeRepairRaw::repair(std::vector<unsigned int> *words, const bool end_of_data)
{
  for (HalfLadder &hl : m_half_ladders)
  {
    step1_ready_strobes(hl, end_of_data);
  }

  const uint64_t ready_bco = end_of_data ? m_max_bco + STROBE : complete_bco();
  std::set<uint64_t> bcos;
  for (const HalfLadder &hl : m_half_ladders)
  {
    for (const Strobe &strobe : hl.strobes)
    {
      if (strobe.bco > m_step2_bco && strobe.bco <= ready_bco)
      {
        bcos.insert(strobe.bco);
      }
    }
  }
  for (const uint64_t bco : bcos)
  {
    step2(bco);
  }
  m_step2_bco = std::max(m_step2_bco, ready_bco);

  for (int fee = 0; fee < NFEE; fee++)
  {
    release(m_half_ladders[fee], words[fee]);
  }
}

// the half-ladder sends no strobe up to this BCO any more, or it is too far behind to wait for it
uint64_t InttStrobeRepairRaw::reached_bco(const HalfLadder &hl) const
{
  const uint64_t max_lag = MAX_LAG_STROBES * STROBE;
  return (m_max_bco > max_lag) ? std::max(hl.last_bco, m_max_bco - max_lag) : hl.last_bco;
}

// all strobes up to this BCO are complete on all half-ladders
uint64_t InttStrobeRepairRaw::complete_bco() const
{
  uint64_t bco = std::numeric_limits<uint64_t>::max();
  for (const HalfLadder &hl : m_half_ladders)
  {
    if (!hl.active)
    {
      continue;
    }
    const auto it = std::find_if(hl.strobes.begin(), hl.strobes.end(), [](const Strobe &strobe) { return !strobe.complete; });
    bco = std::min(bco, it != hl.strobes.end() ? it->bco - 1 : reached_bco(hl));
  }
  return bco;
}

// ---------------------------------------------------------------- step 1

void InttStrobeRepairRaw::step1_ready_strobes(HalfLadder &hl, const bool end_of_data)
{
  for (size_t i = 0; i < hl.strobes.size(); i++)
  {
    Strobe &strobe = hl.strobes[i];
    if (strobe.step1_done)
    {
      continue;
    }
    if (strobe.raw_words.empty())
    {
      strobe.step1_done = true;
      strobe.complete = true;
      continue;
    }
    const uint64_t last_bco = strobe.bco + WAIT_STROBES * STROBE;
    const std::vector<uint32_t> next_words = two_words_after(hl.strobes, i, last_bco);
    if (next_words.size() < 2 && reached_bco(hl) <= last_bco && !end_of_data)
    {
      return;  // wait for more words
    }
    step1(hl, i, next_words);
  }
}

// step 1 for strobes[index], which has hit words. next_words: up to 2 hit words after it.
void InttStrobeRepairRaw::step1(HalfLadder &hl, const size_t index, const std::vector<uint32_t> &next_words)
{
  Strobe &strobe = hl.strobes[index];
  const std::vector<uint32_t> &raw_words = strobe.raw_words;
  Strobe *previous = hl.have_last_word ? previous_strobe(hl.strobes, index) : nullptr;

  for (const uint32_t word : raw_words)
  {
    hl.hot_channels.add(word);
  }
  if (!strobe.learned)
  {
    hl.repeated_step1.add_strobe(raw_words);
  }

  update_state(hl, raw_words, next_words);
  const int state = hl.state.known() ? hl.state.state() : 0;

  // the first word after a strobe change can repeat an old chip/channel part
  bool first_word_repeated = false;
  if (hl.have_last_word)
  {
    const uint32_t first = raw_words.front();
    const bool old = hl.first_words.recent(first) || (!next_words.empty() && ((next_words[0] ^ first) & inttrepair::MASK_C) == 0);
    hl.first_words.add(first);
    first_word_repeated = old && hl.first_words.repeated();
  }

  if (state == 1)
  {
    step1_late_timing(strobe, next_words);
  }
  else if (state == -1)
  {
    step1_early_timing(hl, strobe, previous, first_word_repeated);
  }
  else
  {
    strobe.words = raw_words;
  }
  for (const uint32_t word : strobe.words)
  {
    strobe.hot.push_back(hl.hot_channels.hot(word));
  }

  if (previous)
  {
    previous->complete = true;
  }
  strobe.step1_done = true;
  // without a next word the next strobe with hit words starts anew
  strobe.complete = next_words.empty();
  hl.have_last_word = !next_words.empty();
  hl.last_word = raw_words.back();
}

// follow the state with the pairs whose first word is in this strobe
void InttStrobeRepairRaw::update_state(HalfLadder &hl, const std::vector<uint32_t> &raw_words, const std::vector<uint32_t> &next_words)
{
  std::vector<uint32_t> window;
  if (hl.have_last_word)
  {
    window.push_back(hl.last_word);
  }
  const long begin = (long) window.size();
  window.insert(window.end(), raw_words.begin(), raw_words.end());
  const long end = (long) window.size();
  window.insert(window.end(), next_words.begin(), next_words.end());
  for (const inttrepair::Pair &pair : inttrepair::find_pairs(window, hl.repeated_step1.value()))
  {
    if (pair.word >= begin && pair.word < end)
    {
      hl.state.add(pair);
    }
  }
}

// state +1: the timing part of each hit is in the word after it
void InttStrobeRepairRaw::step1_late_timing(Strobe &strobe, const std::vector<uint32_t> &next_words)
{
  const std::vector<uint32_t> &raw_words = strobe.raw_words;
  for (size_t i = 0; i < raw_words.size(); i++)
  {
    const bool last = (i + 1 == raw_words.size());
    if (last && next_words.empty())
    {
      m_counters.step1_no_partner++;
      break;
    }
    const uint32_t word = join(raw_words[i], last ? next_words[0] : raw_words[i + 1]);
    m_counters.step1_changed += (inttrepair::fphx(word) != inttrepair::fphx(raw_words[i]));
    strobe.words.push_back(word);
  }
}

// state -1: the timing part of each hit is in the word before it. The hit of the first word belongs to the
// previous strobe with hit words.
void InttStrobeRepairRaw::step1_early_timing(HalfLadder &hl, Strobe &strobe, Strobe *previous, const bool first_word_repeated)
{
  const std::vector<uint32_t> &raw_words = strobe.raw_words;
  if (first_word_repeated)
  {
    m_counters.step1_repeated++;
  }
  else if (!previous)
  {
    m_counters.step1_no_partner++;
  }
  else
  {
    m_counters.step1_changed++;
    previous->words.push_back(join(raw_words[0], hl.last_word));
    previous->hot.push_back(hl.hot_channels.hot(raw_words[0]));
  }
  for (size_t i = 1; i < raw_words.size(); i++)
  {
    const uint32_t word = join(raw_words[i], raw_words[i - 1]);
    m_counters.step1_changed += (inttrepair::fphx(word) != inttrepair::fphx(raw_words[i]));
    strobe.words.push_back(word);
  }
}

// ---------------------------------------------------------------- step 2

// step 2 for the strobes with this BCO on all half-ladders
void InttStrobeRepairRaw::step2(const uint64_t bco)
{
  std::array<Strobe *, NFEE> strobes{};
  FphxMap current{};
  bool any = false;
  for (int fee = 0; fee < NFEE; fee++)
  {
    Strobe *strobe = find_strobe(m_half_ladders[fee].strobes, bco);
    if (!strobe || strobe->words.empty())
    {
      continue;
    }
    any = true;
    strobes[fee] = strobe;
    for (size_t i = 0; i < strobe->words.size(); i++)
    {
      if (!strobe->hot[i])
      {
        current[inttrepair::fphx(strobe->words[i])][fee] = true;
      }
    }
  }
  if (!any)
  {
    return;
  }

  const uint64_t previous_bco = (bco >= STROBE) ? bco - STROBE : 0;
  m_fphx_maps.erase(m_fphx_maps.begin(), m_fphx_maps.lower_bound(previous_bco));
  m_fphx_maps[bco] = current;
  const auto it = m_fphx_maps.find(previous_bco);
  const bool have_previous = (bco >= STROBE && it != m_fphx_maps.end());

  for (int fee = 0; fee < NFEE; fee++)
  {
    if (!strobes[fee])
    {
      continue;
    }
    inttrepair::Context context;
    if (have_previous)
    {
      const FphxMap &previous = it->second;
      for (int g = 0; g < 128; g++)
      {
        context.prev[g] = previous[g].count();
        context.prev2[g] = (g > 0) ? (previous[g] | previous[g - 1]).count() : context.prev[g];
        context.cur[g] = current[g].count() - (current[g][fee] ? 1 : 0);
      }
      context.valid = true;
    }
    move_words(m_half_ladders[fee], *strobes[fee], context);
  }
}

// move the words of a strobe that belong to the strobe before
void InttStrobeRepairRaw::move_words(HalfLadder &hl, Strobe &strobe, const inttrepair::Context &context)
{
  const uint64_t bco = strobe.bco;
  if (hl.stay_bco + STROBE != bco)
  {
    hl.stay_words.clear();  // the last strobe with hit words is not the strobe before
  }
  const std::vector<inttrepair::Moved> moves = inttrepair::step2(hl.stay_words, strobe.words, context, strobe.hot);

  const bool can_move = (bco % BCO_ROLLOVER) >= STROBE;
  Strobe stay;
  Strobe moved;
  for (size_t i = 0; i < strobe.words.size(); i++)
  {
    const bool move = can_move && moves[i].kind != inttrepair::STAYS;
    Strobe &target = move ? moved : stay;
    target.words.push_back(move ? moves[i].w : strobe.words[i]);
    target.hot.push_back(strobe.hot[i]);
    if (move)
    {
      m_counters.step2_moved[moves[i].rule]++;
      m_counters.step2_restored += (moves[i].kind == inttrepair::MOVED_RESTORED);
    }
  }
  hl.stay_words = stay.words;
  hl.stay_bco = bco;
  strobe.words = std::move(stay.words);
  strobe.hot = std::move(stay.hot);
  if (moved.words.empty())
  {
    return;
  }

  Strobe *previous = find_strobe(hl.strobes, bco - STROBE);
  if (previous)
  {
    previous->words.insert(previous->words.end(), moved.words.begin(), moved.words.end());
    previous->hot.insert(previous->hot.end(), moved.hot.begin(), moved.hot.end());
    return;
  }
  // the half-ladder did not send the strobe before: make it
  moved.bco = bco - STROBE;
  moved.event_counter = strobe.event_counter;
  moved.step1_done = true;
  moved.complete = true;
  const auto position = std::lower_bound(hl.strobes.begin(), hl.strobes.end(), moved.bco, [](const Strobe &s, const uint64_t b) { return s.bco < b; });
  hl.strobes.insert(position, std::move(moved));
}

// ---------------------------------------------------------------- step 3 and release

void InttStrobeRepairRaw::step3(HalfLadder &hl, Strobe &strobe)
{
  inttrepair::RepeatedFphx &repeated = hl.repeated_step3;
  if (!strobe.learned)
  {
    repeated.add_strobe(strobe.raw_words);
  }
  if (repeated.value() < 0)
  {
    return;
  }
  std::vector<uint32_t> others;
  std::vector<char> others_hot;
  for (size_t i = 0; i < strobe.words.size(); i++)
  {
    if (inttrepair::fphx(strobe.words[i]) != repeated.value())
    {
      others.push_back(strobe.words[i]);
      others_hot.push_back(strobe.hot[i]);
    }
  }
  for (size_t i = 0; i + 1 < others.size(); i++)
  {
    if (inttrepair::neighbours(others[i], others[i + 1]) && !others_hot[i] && !others_hot[i + 1])
    {
      repeated.add_pair(others[i], others[i + 1]);
    }
  }
  if (repeated.remove_all())
  {
    m_counters.step3_all += (long) strobe.words.size();
    strobe.words.clear();
    return;
  }
  m_counters.step3_value += (long) (strobe.words.size() - others.size());
  strobe.words = std::move(others);
}

// step 3 and output of the strobes that step 2 cannot change any more
void InttStrobeRepairRaw::release(HalfLadder &hl, std::vector<unsigned int> &out)
{
  out.insert(out.end(), hl.bad_strobes.begin(), hl.bad_strobes.end());
  hl.bad_strobes.clear();
  while (!hl.strobes.empty() && hl.strobes.front().complete && hl.strobes.front().bco + STROBE <= m_step2_bco)
  {
    Strobe &strobe = hl.strobes.front();
    if (m_do_step3)
    {
      step3(hl, strobe);
    }
    out.push_back(make_header(strobe.bco));
    out.push_back(make_bco_word(strobe.bco));
    out.push_back(strobe.event_counter);
    out.insert(out.end(), strobe.words.begin(), strobe.words.end());
    out.push_back(FOOTER);
    m_counters.words_out += (long) strobe.words.size();
    hl.strobes.pop_front();
  }
}

void InttStrobeRepairRaw::Print(const std::string &name) const
{
  std::array<int, 4> states{};  // state -1, 0, +1, not known
  for (const HalfLadder &hl : m_half_ladders)
  {
    if (hl.active)
    {
      states[hl.state.known() ? hl.state.state() + 1 : 3]++;
    }
  }
  const Counters &n = m_counters;
  std::cout << "InttStrobeRepairRaw " << name << ": strobes " << n.strobes << ", with a bad BCO (not repaired) " << n.bad_strobes
            << ", hit words in " << n.words_in << ", out " << n.words_out << std::endl;
  std::cout << "  half-ladders in state -1: " << states[0] << ", 0: " << states[1] << ", +1: " << states[2] << ", not known: " << states[3] << std::endl;
  std::cout << "  step 1: FPHX_BCO or strobe changed " << n.step1_changed << ", dropped without a partner " << n.step1_no_partner
            << ", dropped with a repeated chip/channel part " << n.step1_repeated << std::endl;
  std::cout << "  step 2: moved by rule 1-4: " << n.step2_moved[1] << " " << n.step2_moved[2] << " " << n.step2_moved[3] << " " << n.step2_moved[4]
            << ", with FPHX_BCO restored " << n.step2_restored << std::endl;
  std::cout << "  step 3 " << (m_do_step3 ? "on" : "off") << ": removed at a repeated FPHX_BCO " << n.step3_value
            << ", with all hits of their half-ladder " << n.step3_all << std::endl;
}
