// rules of the INTT bit shift repair, for the raw hit words of one half-ladder
// hit word: 31-29 ADC, 28-23 chip, 22-16 channel, 14-9 amplitude, 8 full_ROC, 7 full_FPHX, 6-0 FPHX_BCO
#ifndef FUN4ALLRAW_INTTBITSHIFTRULES_H
#define FUN4ALLRAW_INTTBITSHIFTRULES_H

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <cstdlib>
#include <vector>

namespace inttbitshift
{
  // MASK_T: bits that are shifted by one word (ADC, amplitude, flags, FPHX_BCO). MASK_C: chip and channel
  constexpr uint32_t MASK_T = 0xE000FFFFU;
  constexpr uint32_t MASK_C = 0x1FFF0000U;

  inline int fphx(uint32_t w) { return w & 0x7fU; }
  inline int chan(uint32_t w) { return (w >> 16U) & 0x7fU; }
  inline int chip(uint32_t w) { return (w >> 23U) & 0x3fU; }
  inline bool neighbours(uint32_t a, uint32_t b) { return chip(a) == chip(b) && std::abs(chan(a) - chan(b)) == 1; }

  // two consecutive words on neighbouring channels of one chip
  struct Pair
  {
    long word{0};
    std::array<char, 3> agree{};
  };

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

  // shift of one half-ladder: -1, 0, +1 word
  class StateTracker
  {
   public:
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
          clear_sum(k);
        }
      }
      return false;
    }

    bool known() const { return m_known; }
    int state() const { return m_state; }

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

  // shifted bits back to their word, for a list of words
  enum HitFlag : unsigned char
  {
    HIT_OK = 0,
    HIT_NO_PARTNER = 2,
    HIT_LOST = 3
  };

  struct Hit
  {
    uint32_t w{0};
    long strobe{0};
    unsigned char flag{HIT_OK};
  };

  inline std::vector<Hit> fix_shift(const std::vector<uint32_t> &words, int state, const std::vector<char> &lost)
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

  // hits written after the next strobe header
  constexpr int CARRY_DELTA = 40;
  constexpr double CHIP_LAT = 2.0;
  constexpr double CHIP_DT = 0.5;
  constexpr double CHIP_OPEN = 117.5;
  constexpr int ORDER_MIN = 100;
  constexpr int LATE_MIN = 115;

  inline int core_value(int f)
  {
    const int m = f % 4;
    return m == 3 ? 0 : m;
  }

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
    MOVED = 1,
    MOVED_RESTORED = 2
  };

  struct Moved
  {
    unsigned char kind{STAYS};
    unsigned char rule{0};
    uint32_t w{0};
  };

  inline std::vector<Moved> move_carryover(const std::vector<uint32_t> &prev, const std::vector<uint32_t> &cur, const Context &ctx, const std::vector<char> &hot)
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

    std::vector<int> min_after(n + 1, 999);
    for (long i = (long) n - 1; i >= 0; i--)
    {
      min_after[i] = min_after[i + 1];
      if (!hot[i] && fphx(cur[i]) >= 3)
      {
        min_after[i] = std::min(min_after[i], fphx(cur[i]));
      }
    }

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

    std::array<signed char, 64> phase;
    std::array<int, 64> last_moved;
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

  // repeated FPHX_BCO: a value with a hit word in more than 30% of the strobes
  class RepeatedFphx
  {
   public:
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
        m_npairs = 0;
        m_nsame = 0;
      }
      m_value = value;
    }

    void add_pair(uint32_t a, uint32_t b)
    {
      const bool same = std::abs(fphx(a) - fphx(b)) <= 1;
      m_npairs = m_npairs * PAIR_DECAY + 1;
      m_nsame = m_nsame * PAIR_DECAY + (same ? 1 : 0);
    }

    int value() const { return m_value; }
    bool remove_all() const { return m_value >= 0 && (m_npairs < MIN_PAIRS || m_nsame < PAIR_MIN * m_npairs); }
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
}  // namespace inttbitshift

#endif
