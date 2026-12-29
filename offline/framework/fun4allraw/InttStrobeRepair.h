// Repair of the raw INTT hit words of one half-ladder (one FELIX channel).
//
// Hit word: bits 31-29 ADC, 28-23 chip, 22-16 channel, 14-9 amplitude, 8 full_ROC, 7 full_FPHX, 6-0 FPHX_BCO.
// Chip/channel part: MASK_C. Timing part (ADC, amplitude, flags, FPHX_BCO): MASK_T.
//
// Step 1: on some half-ladders the timing part of a hit is one word later (state +1) or one word
// earlier (state -1) than its chip/channel part. The state is found from the data: two hits on
// neighbouring channels of one chip in consecutive words come from one particle, so they have the
// same FPHX_BCO.
//
// Step 2: a chip sends about 2 words per crossing. Words it has not sent by the end of the strobe
// are written after the next strobe header. They are moved back to the strobe before.
//
// Step 3: on a few half-ladders one FPHX_BCO value is in many hit words, in most strobes (repeated
// FPHX_BCO), and it comes and goes in time. The hit words at that FPHX_BCO are removed. If less than
// 0.98 of the pairs of the other hit words have the same FPHX_BCO, all hit words of the half-ladder
// are removed.
#ifndef INTTREPAIR_INTTSTROBEREPAIR_H
#define INTTREPAIR_INTTSTROBEREPAIR_H

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <cstdlib>
#include <vector>

namespace inttrepair
{
  constexpr uint32_t MASK_T = 0xE000FFFFU;
  constexpr uint32_t MASK_C = 0x1FFF0000U;

  inline int fphx(uint32_t w) { return w & 0x7fU; }
  inline int chan(uint32_t w) { return (w >> 16U) & 0x7fU; }
  inline int chip(uint32_t w) { return (w >> 23U) & 0x3fU; }
  inline bool neighbours(uint32_t a, uint32_t b) { return chip(a) == chip(b) && std::abs(chan(a) - chan(b)) == 1; }

  // ---------------------------------------------------------------- step 1

  // Two consecutive words on neighbouring channels of one chip.
  // agree[d + 1]: the FPHX_BCO of the two hits is the same if the state is d (-1, 0, +1).
  struct Pair
  {
    long word{0};  // index of the first word of the pair
    std::array<char, 3> agree{};
  };

  // skip: a repeated FPHX_BCO of the half-ladder (step 3), -1 if there is none. A pair is left out if one
  // of the four words it compares (i-1 to i+2) has this FPHX_BCO: these words agree or disagree in every
  // state and hide the state. Run 79516, L3 phi=8 s/n=0 and L5 phi=7 s/n=0 (26% and 54% of the words at
  // FPHX_BCO 0): best state +1 at 0.79 and 0.71 with all pairs, 0.97 and 0.99 without these pairs.
  inline std::vector<Pair> find_pairs(const std::vector<uint32_t> &words, int skip = -1)
  {
    std::vector<Pair> pairs;
    const long n = words.size();
    for (long i = 1; i + 2 < n; i++)
    {
      if (!neighbours(words[i], words[i + 1]))
      {
        continue;
      }
      if (skip >= 0 && (fphx(words[i - 1]) == skip || fphx(words[i]) == skip || fphx(words[i + 1]) == skip || fphx(words[i + 2]) == skip))
      {
        continue;
      }
      Pair p;
      p.word = i;
      for (int d = -1; d <= 1; d++)
      {
        p.agree[d + 1] = (fphx(words[i + d]) == fphx(words[i + 1 + d])) ? 1 : 0;
      }
      pairs.push_back(p);
    }
    return pairs;
  }

  // Follows the state of one half-ladder. Give it the pairs in the order of the data.
  // First state: the state that most of the first 30 pairs agree with.
  // Change of state: a CUSUM test of each other state against the current one.
  class StateTracker
  {
   public:
    // returns true if the state changed with this pair
    bool add(const Pair &p)
    {
      if (!m_known)
      {
        for (int k = 0; k < 3; k++)
        {
          m_votes[k] += p.agree[k];
        }
        m_nvotes++;
        if (m_nvotes < MIN_PAIRS)
        {
          return false;
        }
        const int best = std::max_element(m_votes.begin(), m_votes.end()) - m_votes.begin();
        int second = 0;
        for (int k = 0; k < 3; k++)
        {
          if (k != best)
          {
            second = std::max(second, m_votes[k]);
          }
        }
        if (m_votes[best] >= PURITY * m_nvotes && m_votes[best] - second >= THRESHOLD)
        {
          m_known = true;
          m_state = best - 1;
          clear_sums();
        }
        else if (m_nvotes >= 40 * MIN_PAIRS)
        {
          // no state describes the pairs: start again
          m_votes.fill(0);
          m_nvotes = 0;
        }
        return false;
      }

      const int cur = m_state + 1;
      for (int k = 0; k < 3; k++)
      {
        if (k == cur)
        {
          continue;
        }
        m_sum[k] += p.agree[k] - p.agree[cur];
        m_npairs[k]++;
        m_nagree[k] += p.agree[k];
        if (m_sum[k] <= 0)
        {
          clear_sum(k);
        }
        if (m_sum[k] >= THRESHOLD && m_nagree[k] >= PURITY * m_npairs[k])
        {
          m_state = k - 1;
          clear_sums();
          return true;
        }
        if (m_npairs[k] > 400)
        {
          // long stretch without a decision (noisy chip): start again
          clear_sum(k);
        }
      }
      return false;
    }

    bool known() const { return m_known; }
    int state() const { return m_state; }

    // start in a state found before (in the learning pass)
    void set_state(int s)
    {
      m_known = true;
      m_state = s;
      m_votes.fill(0);
      m_nvotes = 0;
      clear_sums();
    }

   private:
    static constexpr int MIN_PAIRS = 30;
    static constexpr int THRESHOLD = 8;
    static constexpr double PURITY = 0.9;

    void clear_sum(int k)
    {
      m_sum[k] = 0;
      m_npairs[k] = 0;
      m_nagree[k] = 0;
    }
    void clear_sums()
    {
      for (int k = 0; k < 3; k++)
      {
        clear_sum(k);
      }
    }

    bool m_known{false};
    int m_state{0};
    std::array<int, 3> m_votes{};
    int m_nvotes{0};
    std::array<int, 3> m_sum{};
    std::array<int, 3> m_npairs{};
    std::array<int, 3> m_nagree{};
  };

  // On a few half-ladders in state -1 the first word after a strobe change has an old chip/channel
  // part that repeats from strobe to strobe (the chip/channel part of the last hit is lost).
  // Give it the first word after every strobe change.
  // repeated(): the half-ladder has this problem (the first word repeats in more than 30% of strobes).
  // recent(): the chip/channel part of a first word is one of the last 3 first words. Call it before add().
  class RepeatFinder
  {
   public:
    void add(uint32_t first_word)
    {
      const uint32_t c = first_word & MASK_C;
      const bool rep = m_n > 0 && c == m_recent[0];
      m_rate = 0.95 * m_rate + (rep ? 0.05 : 0.);
      m_recent[2] = m_recent[1];
      m_recent[1] = m_recent[0];
      m_recent[0] = c;
      m_n = std::min(m_n + 1, 3);
    }
    bool repeated() const { return m_rate > 0.3; }
    bool recent(uint32_t first_word) const
    {
      const uint32_t c = first_word & MASK_C;
      for (int i = 0; i < m_n; i++)
      {
        if (m_recent[i] == c)
        {
          return true;
        }
      }
      return false;
    }

   private:
    std::array<uint32_t, 3> m_recent{};
    int m_n{0};
    double m_rate{0};
  };

  enum HitFlag : unsigned char
  {
    HIT_OK = 0,
    HIT_NO_PARTNER = 2,  // the word with the timing part is outside the event
    HIT_LOST = 3         // repeated old chip/channel part, no hit is made from it
  };

  struct Hit
  {
    uint32_t w{0};    // hit word after step 1
    long strobe{0};   // index of the word whose strobe the hit belongs to
    unsigned char flag{HIT_OK};
  };

  // Step 1: put the timing part back to its chip/channel part. state is -1, 0 or +1.
  // lost[j] = 1 marks a word with a repeated old chip/channel part.
  inline std::vector<Hit> step1(const std::vector<uint32_t> &words, int state, const std::vector<char> &lost)
  {
    const long n = words.size();
    std::vector<Hit> hits(n);
    for (long j = 0; j < n; j++)
    {
      Hit &h = hits[j];
      h.w = words[j];
      h.strobe = j;
      if (state == -1 && lost[j])
      {
        h.flag = HIT_LOST;
      }
      else if (state != 0)
      {
        const long k = j + state;
        if (k < 0 || k >= n)
        {
          h.flag = HIT_NO_PARTNER;
        }
        else
        {
          h.w = (words[j] & MASK_C) | (words[k] & MASK_T);
          h.strobe = std::min(j, k);
        }
      }
    }
    return hits;
  }

  // ---------------------------------------------------------------- step 2

  constexpr int CARRY_DELTA = 40;      // largest fall of the FPHX_BCO inside one strobe is 36 (72 words of one chip)
  constexpr double CHIP_LAT = 2.0;     // crossings from a hit to the first word of its chip
  constexpr double CHIP_DT = 0.5;      // crossings per word of one chip
  constexpr double CHIP_OPEN = 117.5;  // the chip was still sending at the end of the strobe
  constexpr int ORDER_MIN = 100;       // rule 3 only for FPHX_BCO from here on
  constexpr int LATE_MIN = 115;        // rule 2 only for FPHX_BCO from here on

  // FPHX_BCO given to a hit of crossing f that was still inside the chip at the strobe end
  inline int core_value(int f)
  {
    const int m = f % 4;
    return m == 3 ? 0 : m;
  }

  // Number of half-ladders with a word of each FPHX_BCO, in the strobe before (prev), with a word of
  // FPHX_BCO g or g-1 in the strobe before (prev2, each half-ladder once), and in this strobe (cur, this
  // half-ladder not counted). Busy channels are not counted.
  struct Context
  {
    std::array<unsigned short, 128> prev{};
    std::array<unsigned short, 128> prev2{};
    std::array<unsigned short, 128> cur{};
    bool valid{false};
  };

  enum MoveKind : unsigned char
  {
    STAYS = 0,
    MOVED = 1,          // moved to the strobe before, FPHX_BCO kept
    MOVED_RESTORED = 2  // moved to the strobe before, FPHX_BCO restored
  };

  struct Moved
  {
    unsigned char kind{STAYS};
    unsigned char rule{0};  // 1 chip still sending, 2 late crossing seen by other half-ladders, 3 order of the words, 4 from inside the chip
    uint32_t w{0};          // word after step 2
  };

  // prev: words that stay in the strobe before (after its own step 2), empty if that strobe is not the one just before.
  // cur: all words of this strobe. hot: same size as cur, 1 for words of busy channels (never moved).
  inline std::vector<Moved> step2(const std::vector<uint32_t> &prev, const std::vector<uint32_t> &cur, const Context &ctx, const std::vector<char> &hot)
  {
    const size_t n = cur.size();
    std::vector<Moved> out(n);
    for (size_t i = 0; i < n; i++)
    {
      out[i].w = cur[i];
    }
    if (n == 0)
    {
      return out;
    }

    // per chip: crossing at which it sent its last word of the strobe before, and that word's FPHX_BCO
    std::array<double, 64> send_end;
    std::array<int, 64> last_fphx;
    send_end.fill(-1);
    last_fphx.fill(-1);
    for (const uint32_t x : prev)
    {
      const int c = chip(x);
      const double t = fphx(x) + CHIP_LAT;
      send_end[c] = (send_end[c] < 0) ? t : std::max(t, send_end[c] + CHIP_DT);
      last_fphx[c] = fphx(x);
    }

    // lowest FPHX_BCO from word i on (busy channels and FPHX_BCO 0-2 not counted)
    std::vector<int> min_after(n + 1, 999);
    for (long i = (long) n - 1; i >= 0; i--)
    {
      min_after[i] = min_after[i + 1];
      if (!hot[i] && fphx(cur[i]) >= 3)
      {
        min_after[i] = std::min(min_after[i], fphx(cur[i]));
      }
    }

    // latest crossing with a collision at the end of the strobe before, seen by the other half-ladders
    int late = -1;
    if (ctx.valid)
    {
      for (int g = 119; g >= LATE_MIN; g--)
      {
        if (ctx.prev[g] >= 3 && ctx.prev[g] > 2 * ctx.cur[g])
        {
          late = g;
          break;
        }
      }
    }

    // per chip: 0 sent words can still follow, 1 only words from inside the chip can follow, 2 done
    std::array<signed char, 64> phase;
    std::array<int, 64> last_moved;  // FPHX_BCO of the last moved word of the chip
    phase.fill(0);
    last_moved.fill(-1);
    for (size_t i = 0; i < n; i++)
    {
      if (hot[i])
      {
        continue;
      }
      const uint32_t x = cur[i];
      const int c = chip(x);
      const int g = fphx(x);
      if (phase[c] == 2)
      {
        continue;
      }
      const bool open = (send_end[c] >= CHIP_OPEN);

      if (phase[c] == 0 && g >= 3)
      {
        int rule = 0;
        const int base = (last_moved[c] >= 0) ? last_moved[c] : last_fphx[c];
        const int seen_before = ctx.prev2[g];
        if ((open || last_moved[c] >= 0) && base >= 0 && g >= base && g <= base + 2)
        {
          rule = 1;
        }
        else if (g >= ORDER_MIN && g - min_after[i + 1] >= CARRY_DELTA)
        {
          rule = 3;
        }
        else if (g >= LATE_MIN && ctx.valid && seen_before >= 3 && seen_before > 2 * ctx.cur[g])
        {
          rule = 2;
        }
        if (rule)
        {
          out[i].kind = MOVED;
          out[i].rule = rule;
          last_moved[c] = g;
          continue;
        }
      }

      if (g <= 2)
      {
        int base = -1;
        if (last_moved[c] >= 0)
        {
          base = last_moved[c];
        }
        else if (open)
        {
          base = last_fphx[c];
        }
        else if (late >= 0 && g != 0)
        {
          // No information from the chip: only FPHX_BCO 1 and 2 are restored.
          // FPHX_BCO 0 is not changed: most words at FPHX_BCO 0 do not come from a late collision.
          base = late;
        }
        if (base >= 0)
        {
          for (int k = 0; k < 4; k++)
          {
            const int f = base + k;
            if (f <= 119 && core_value(f) == g)
            {
              out[i].kind = MOVED_RESTORED;
              out[i].rule = 4;
              out[i].w = (x & ~0x7fU) | (uint32_t) f;
              last_moved[c] = f;
              phase[c] = 1;
              break;
            }
          }
          if (out[i].kind == MOVED_RESTORED)
          {
            continue;
          }
        }
      }
      phase[c] = 2;
    }
    return out;
  }

  // Busy channels of one half-ladder: more than 10 times the mean number of words per channel,
  // after 20000 words.
  class HotFinder
  {
   public:
    void add(uint32_t w)
    {
      m_count[(w >> 16U) & 0x1fffU]++;
      m_total++;
    }
    bool hot(uint32_t w) const
    {
      const unsigned int c = m_count[(w >> 16U) & 0x1fffU];
      return m_total >= 20000 && c > 10 * (double) m_total / (26 * 128);
    }

   private:
    std::array<unsigned int, 8192> m_count{};
    unsigned long m_total{0};
  };

  // ---------------------------------------------------------------- step 3

  // Repeated FPHX_BCO of one half-ladder: an FPHX_BCO value with a hit word in more than 30% of the
  // strobes. All hits of one collision are in one strobe, so a large collision counts only once.
  // Run 82420: repeated FPHX_BCO in 59-100% of the strobes; any FPHX_BCO of the other half-ladders in at
  // most 22% (a noisy one), most of them 2-3%. Counted on the hit words before step 1, over about the
  // last 1000 strobes (weights fall by e for every 1000 strobes), from 50 strobes on.
  // While there is a repeated FPHX_BCO, the pairs of the hit words without it are counted, over about
  // the last 1000 pairs, without the pairs with a busy channel. If less than 0.98 of them have the same
  // FPHX_BCO or differ by 1 (two hits of one track can be one crossing apart), all hit words of the
  // half-ladder are removed. This is also done until 100 pairs are counted.
  // The share counts only the strobes in which the half-ladder has hit words, so that a repeated value
  // is also found on a half-ladder with few hits. This needs many filled bunches: with only a few,
  // the hits of normal half-ladders are on a few FPHX_BCO values, and step 3 must not be used.
  class RepeatedFphx
  {
   public:
    // hit words before step 1 of one strobe; give each strobe once, in time order
    void add_strobe(const std::vector<uint32_t> &words)
    {
      if (words.empty())
      {
        return;
      }
      std::array<bool, 128> seen{};
      for (const uint32_t w : words)
      {
        seen[fphx(w)] = true;
      }
      for (int g = 0; g < 128; g++)
      {
        m_count[g] = m_count[g] * STROBE_DECAY + (seen[g] ? 1 : 0);
      }
      m_nstrobe = m_nstrobe * STROBE_DECAY + 1;
      const int top = std::max_element(m_count.begin(), m_count.end()) - m_count.begin();
      const int value = (m_nstrobe >= MIN_STROBES && m_count[top] > SHARE * m_nstrobe) ? top : -1;
      if (value != m_value)
      {
        // a new repeated FPHX_BCO: its pairs are counted from here on
        m_npairs = 0;
        m_nsame = 0;
      }
      m_value = value;
    }

    // one pair of hit words after steps 1 and 2, without the hit words at the repeated FPHX_BCO
    void add_pair(uint32_t a, uint32_t b)
    {
      const bool same = std::abs(fphx(a) - fphx(b)) <= 1;
      m_npairs = m_npairs * PAIR_DECAY + 1;
      m_nsame = m_nsame * PAIR_DECAY + (same ? 1 : 0);
    }

    // repeated FPHX_BCO, -1 if there is none
    int value() const { return m_value; }
    // remove all hit words of the half-ladder
    bool remove_all() const { return m_value >= 0 && (m_npairs < MIN_PAIRS || m_nsame < PAIR_MIN * m_npairs); }
    // largest share of the strobes with a hit word at one FPHX_BCO
    double share() const { return m_nstrobe > 0 ? *std::max_element(m_count.begin(), m_count.end()) / m_nstrobe : 0; }
    double pairs_same() const { return m_npairs > 0 ? m_nsame / m_npairs : 0; }

   private:
    static constexpr double STROBE_DECAY = 1 - 1. / 1000;
    static constexpr double MIN_STROBES = 50;
    static constexpr double SHARE = 0.3;
    static constexpr double PAIR_DECAY = 1 - 1. / 1000;
    static constexpr double MIN_PAIRS = 100;
    static constexpr double PAIR_MIN = 0.98;

    std::array<double, 128> m_count{};
    double m_nstrobe{0};
    int m_value{-1};
    double m_npairs{0};
    double m_nsame{0};
  };
}  // namespace inttrepair

#endif
