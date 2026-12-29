#include "InttRepairReco.h"

#include <ffarawobjects/InttRawHit.h>
#include <ffarawobjects/InttRawHitContainer.h>

#include <fun4all/Fun4AllReturnCodes.h>

#include <phool/getClass.h>

#include <algorithm>
#include <bitset>
#include <cstdint>
#include <iostream>
#include <map>
#include <vector>

namespace
{
  const int NSERVER = 8;
  const int NFEE = 14;

  struct HitData
  {
    uint64_t bco{0};
    int32_t packetid{0};
    uint32_t word{0};
    uint16_t fee{0};
    uint16_t channel_id{0};
    uint16_t chip_id{0};
    uint16_t adc{0};
    uint16_t fphx{0};
    uint16_t full_fphx{0};
    uint16_t full_roc{0};
    uint16_t amplitude{0};
    uint32_t event_counter{0};
    bool keep{true};
  };

  uint32_t pack(const HitData &h)
  {
    return ((uint32_t) (h.adc & 0x7U) << 29U) | ((uint32_t) (h.chip_id & 0x3fU) << 23U) | ((uint32_t) (h.channel_id & 0x7fU) << 16U) |
           ((uint32_t) (h.amplitude & 0x3fU) << 9U) | ((uint32_t) (h.full_roc & 0x1U) << 8U) | ((uint32_t) (h.full_fphx & 0x1U) << 7U) |
           (uint32_t) (h.fphx & 0x7fU);
  }

  void set_timing(HitData &h, const uint32_t w)
  {
    h.adc = (w >> 29U) & 0x7U;
    h.amplitude = (w >> 9U) & 0x3fU;
    h.full_roc = (w >> 8U) & 0x1U;
    h.full_fphx = (w >> 7U) & 0x1U;
    h.fphx = w & 0x7fU;
  }

  struct Stream
  {
    std::vector<unsigned int> idx;
    std::vector<uint32_t> w;
    std::vector<uint64_t> bco;
    std::vector<char> lost;
    std::vector<inttbitshift::Hit> after1;
    int state{9};
  };

  struct Strobe
  {
    uint64_t bco{0};
    std::vector<unsigned int> hit;
    std::vector<uint32_t> w;
    std::vector<char> hot;
  };

  bool later(uint64_t b, uint64_t last)
  {
    return b > last || last - b > (1ULL << 39U);
  }

  void count_words(inttbitshift::RepeatedFphx &r, uint64_t &last, const Stream &t)
  {
    size_t j = 0;
    while (j < t.w.size())
    {
      size_t k = j;
      while (k < t.w.size() && t.bco[k] == t.bco[j])
      {
        k++;
      }
      if (later(t.bco[j], last))
      {
        r.add_strobe(std::vector<uint32_t>(t.w.begin() + j, t.w.begin() + k));
        last = t.bco[j];
      }
      j = k;
    }
  }

  std::array<bool, 128> fphx_seen(const Strobe &b)
  {
    std::array<bool, 128> seen{};
    for (size_t k = 0; k < b.w.size(); k++)
    {
      if (!b.hot[k])
      {
        seen[inttbitshift::fphx(b.w[k])] = true;
      }
    }
    return seen;
  }
}  // namespace

InttRepairReco::InttRepairReco(const std::string &name)
  : SubsysReco(name)
{
  m_state.fill(9);
  m_first.fill(9);
}

void InttRepairReco::SetLearnOnly(const bool b)
{
  if (m_learn && !b)
  {
    for (int hl = 0; hl < NHL; hl++)
    {
      m_tracker[hl] = inttbitshift::StateTracker();
      if (m_first[hl] != 9)
      {
        m_tracker[hl].set_state(m_first[hl]);
      }
    }
  }
  m_learn = b;
}

int InttRepairReco::process_event(PHCompositeNode *topNode)
{
  std::array<InttRawHitContainer *, NSERVER> cont{};
  std::array<std::vector<HitData>, NSERVER> hits;
  for (int s = 0; s < NSERVER; s++)
  {
    cont[s] = findNode::getClass<InttRawHitContainer>(topNode, "INTTRAWHIT_" + std::to_string(s));
    if (!cont[s])
    {
      continue;
    }
    const unsigned int n = cont[s]->get_nhits();
    hits[s].resize(n);
    for (unsigned int i = 0; i < n; i++)
    {
      InttRawHit *h = cont[s]->get_hit(i);
      HitData &d = hits[s][i];
      d.bco = h->get_bco();
      d.packetid = h->get_packetid();
      d.word = h->get_word();
      d.fee = h->get_fee();
      d.channel_id = h->get_channel_id();
      d.chip_id = h->get_chip_id();
      d.adc = h->get_adc();
      d.fphx = h->get_FPHX_BCO();
      d.full_fphx = h->get_full_FPHX();
      d.full_roc = h->get_full_ROC();
      d.amplitude = h->get_amplitude();
      d.event_counter = h->get_event_counter();
    }
  }

  if (std::none_of(cont.begin(), cont.end(), [](const InttRawHitContainer *c) { return c != nullptr; }))
  {
    if (!m_nonode_warned)
    {
      std::cout << Name() << ": no INTTRAWHIT_0..7 node, the INTT hits are not repaired."
                << " A single INTTRAWHIT node is not supported." << std::endl;
      m_nonode_warned = true;
    }
    return m_learn ? Fun4AllReturnCodes::ABORTEVENT : Fun4AllReturnCodes::EVENT_OK;
  }

  std::array<Stream, NHL> streams;
  for (int s = 0; s < NSERVER; s++)
  {
    std::array<std::vector<unsigned int>, NFEE> byfee;
    for (unsigned int i = 0; i < hits[s].size(); i++)
    {
      if (hits[s][i].fee < NFEE)
      {
        byfee[hits[s][i].fee].push_back(i);
      }
    }
    for (int fee = 0; fee < NFEE; fee++)
    {
      auto &v = byfee[fee];
      std::stable_sort(v.begin(), v.end(), [&](unsigned int a, unsigned int b) { return hits[s][a].bco < hits[s][b].bco; });
      Stream &t = streams[s * NFEE + fee];
      t.idx = v;
      for (const unsigned int i : v)
      {
        t.w.push_back(pack(hits[s][i]));
        t.bco.push_back(hits[s][i].bco);
      }
    }
  }

  if (m_learn)
  {
    m_nlearned++;
    for (int hl = 0; hl < NHL; hl++)
    {
      count_words(m_rfphx[hl], m_word_bco[hl], streams[hl]);
      for (const inttbitshift::Pair &p : inttbitshift::find_pairs(streams[hl].w, m_rfphx[hl].value()))
      {
        m_tracker[hl].add(p);
        if (m_first[hl] == 9 && m_tracker[hl].known())
        {
          m_first[hl] = m_tracker[hl].state();
        }
      }
    }
    return Fun4AllReturnCodes::ABORTEVENT;
  }
  m_nevent++;

  for (int hl = 0; hl < NHL; hl++)
  {
    Stream &t = streams[hl];
    for (const uint32_t x : t.w)
    {
      m_hot[hl].add(x);
    }
    count_words(m_rfphx[hl], m_word_bco[hl], t);
    for (const inttbitshift::Pair &p : inttbitshift::find_pairs(t.w, m_rfphx[hl].value()))
    {
      m_tracker[hl].add(p);
    }
    t.state = m_tracker[hl].known() ? m_tracker[hl].state() : 9;
    m_state[hl] = t.state;

    t.lost.assign(t.w.size(), 0);
    std::vector<size_t> first;
    for (size_t j = 1; j < t.w.size(); j++)
    {
      if (t.bco[j] != t.bco[j - 1])
      {
        first.push_back(j);
      }
    }
    for (size_t f = 0; f < first.size(); f++)
    {
      const size_t j = first[f];
      const bool old = m_repeat[hl].recent(t.w[j]) || (f + 1 < first.size() && ((t.w[first[f + 1]] ^ t.w[j]) & inttbitshift::MASK_C) == 0);
      m_repeat[hl].add(t.w[j]);
      if (t.state == -1 && m_repeat[hl].repeated() && old)
      {
        t.lost[j] = 1;
      }
    }
  }

  if (!m_fix_bitshift && !m_move_carryover && !m_remove_repeated_bco)
  {
    return Fun4AllReturnCodes::EVENT_OK;
  }

  for (int hl = 0; hl < NHL; hl++)
  {
    Stream &t = streams[hl];
    const int s = hl / NFEE;
    m_nhit += t.w.size();
    if (t.state == 9)
    {
      m_nunknown += t.w.size();
    }
    if (!m_fix_bitshift || t.state == 9)
    {
      t.after1.resize(t.w.size());
      for (size_t j = 0; j < t.w.size(); j++)
      {
        t.after1[j].w = t.w[j];
        t.after1[j].strobe = j;
      }
      continue;
    }
    t.after1 = inttbitshift::fix_shift(t.w, t.state, t.lost);
    for (size_t j = 0; j < t.after1.size(); j++)
    {
      HitData &d = hits[s][t.idx[j]];
      const inttbitshift::Hit &h = t.after1[j];
      if (h.flag != inttbitshift::HIT_OK)
      {
        d.keep = false;
        (h.flag == inttbitshift::HIT_LOST ? m_nlost : m_nedge)++;
        continue;
      }
      const uint64_t bco = t.bco[h.strobe];
      if (h.w != t.w[j] || bco != d.bco)
      {
        m_nretimed += (inttbitshift::fphx(h.w) != inttbitshift::fphx(t.w[j]) || bco != d.bco);
        set_timing(d, h.w);
        d.bco = bco;
      }
    }
  }

  if (m_move_carryover)
  {
    std::array<std::vector<Strobe>, NHL> strobes;
    std::map<uint64_t, std::array<std::bitset<NHL>, 128>> nhl_fphx;
    for (int hl = 0; hl < NHL; hl++)
    {
      Stream &t = streams[hl];
      const int s = hl / NFEE;
      std::vector<unsigned int> order;
      for (size_t j = 0; j < t.after1.size(); j++)
      {
        if (hits[s][t.idx[j]].keep)
        {
          order.push_back(t.idx[j]);
        }
      }
      std::stable_sort(order.begin(), order.end(), [&](unsigned int a, unsigned int b) { return hits[s][a].bco < hits[s][b].bco; });
      for (const unsigned int i : order)
      {
        const HitData &d = hits[s][i];
        if (strobes[hl].empty() || strobes[hl].back().bco != d.bco)
        {
          strobes[hl].emplace_back();
          strobes[hl].back().bco = d.bco;
        }
        const uint32_t x = pack(d);
        strobes[hl].back().hit.push_back(i);
        strobes[hl].back().w.push_back(x);
        strobes[hl].back().hot.push_back(m_hot[hl].hot(x));
      }
      for (const Strobe &b : strobes[hl])
      {
        const std::array<bool, 128> seen = fphx_seen(b);
        auto &set = nhl_fphx[b.bco];
        for (int g = 0; g < 128; g++)
        {
          set[g][hl] = set[g][hl] || seen[g];
        }
      }
    }

    const std::vector<uint32_t> none;
    for (int hl = 0; hl < NHL; hl++)
    {
      const int s = hl / NFEE;
      std::vector<uint32_t> prev_stay;
      uint64_t prev_bco = 0;
      bool have_prev = false;
      for (const Strobe &b : strobes[hl])
      {
        const bool adjacent = have_prev && prev_bco + 120 == b.bco;
        inttbitshift::Context ctx;
        const auto itp = (b.bco >= 120) ? nhl_fphx.find(b.bco - 120) : nhl_fphx.end();
        const auto itc = nhl_fphx.find(b.bco);
        if (itp != nhl_fphx.end() && itc != nhl_fphx.end())
        {
          const std::array<bool, 128> seen = fphx_seen(b);
          for (int g = 0; g < 128; g++)
          {
            ctx.prev[g] = itp->second[g].count();
            ctx.prev2[g] = (g > 0) ? (itp->second[g] | itp->second[g - 1]).count() : ctx.prev[g];
            ctx.cur[g] = itc->second[g].count() - (seen[g] ? 1 : 0);
          }
          ctx.valid = true;
        }
        const std::vector<inttbitshift::Moved> mv = inttbitshift::move_carryover(adjacent ? prev_stay : none, b.w, ctx, b.hot);
        std::vector<uint32_t> stay;
        for (size_t k = 0; k < b.w.size(); k++)
        {
          if (mv[k].kind == inttbitshift::STAYS || b.bco < 120)
          {
            stay.push_back(b.w[k]);
            continue;
          }
          HitData &d = hits[s][b.hit[k]];
          d.bco = b.bco - 120;
          d.fphx = inttbitshift::fphx(mv[k].w);
          m_nmoved++;
          m_nrestored += (mv[k].kind == inttbitshift::MOVED_RESTORED);
          m_nrule[mv[k].rule]++;
        }
        prev_stay = stay;
        prev_bco = b.bco;
        have_prev = true;
      }
    }
  }

  if (m_remove_repeated_bco)
  {
    for (int hl = 0; hl < NHL; hl++)
    {
      inttbitshift::RepeatedFphx &r = m_rfphx[hl];
      const int v = r.value();
      if (v < 0)
      {
        continue;
      }
      const int s = hl / NFEE;
      std::vector<unsigned int> order = streams[hl].idx;
      std::sort(order.begin(), order.end());
      std::map<uint64_t, std::vector<uint32_t>> bystrobe;
      for (const unsigned int i : order)
      {
        const HitData &d = hits[s][i];
        if (d.keep && d.fphx != v)
        {
          bystrobe[d.bco].push_back(pack(d));
        }
      }
      for (const auto &[bco, w] : bystrobe)
      {
        if (!later(bco, m_pair_bco[hl]))
        {
          continue;
        }
        m_pair_bco[hl] = bco;
        for (size_t j = 0; j + 1 < w.size(); j++)
        {
          if (inttbitshift::neighbours(w[j], w[j + 1]) && !m_hot[hl].hot(w[j]) && !m_hot[hl].hot(w[j + 1]))
          {
            r.add_pair(w[j], w[j + 1]);
          }
        }
      }
      const bool all = r.remove_all();
      m_ev_rep[hl]++;
      m_ev_value[hl][v]++;
      m_ev_all[hl] += all;
      for (const unsigned int i : order)
      {
        HitData &d = hits[s][i];
        if (!d.keep)
        {
          continue;
        }
        if (all)
        {
          d.keep = false;
          m_nrm_all++;
        }
        else if (d.fphx == v)
        {
          d.keep = false;
          m_nrm_value++;
        }
      }
    }
  }

  for (int s = 0; s < NSERVER; s++)
  {
    if (!cont[s])
    {
      continue;
    }
    cont[s]->Reset();
    for (const HitData &d : hits[s])
    {
      if (!d.keep)
      {
        continue;
      }
      InttRawHit *h = cont[s]->AddHit();
      h->set_bco(d.bco);
      h->set_packetid(d.packetid);
      h->set_word(d.word);
      h->set_fee(d.fee);
      h->set_channel_id(d.channel_id);
      h->set_chip_id(d.chip_id);
      h->set_adc(d.adc);
      h->set_FPHX_BCO(d.fphx);
      h->set_full_FPHX(d.full_fphx);
      h->set_full_ROC(d.full_roc);
      h->set_amplitude(d.amplitude);
      h->set_event_counter(d.event_counter);
    }
  }
  return Fun4AllReturnCodes::EVENT_OK;
}

int InttRepairReco::End(PHCompositeNode * /*topNode*/)
{
  int nfirst = 0;
  for (const int st : m_first)
  {
    nfirst += (st != 9);
  }
  int nstate[4] = {};
  for (const int st : m_state)
  {
    nstate[st == 9 ? 3 : st + 1]++;
  }
  std::cout << "InttRepairReco: learning pass " << m_nlearned << " events, state found for " << nfirst << " of " << NHL << " half-ladders" << std::endl;
  std::cout << "InttRepairReco: repaired events " << m_nevent << ", bit shift " << m_fix_bitshift << ", hits after the strobe header " << m_move_carryover << std::endl;
  std::cout << "InttRepairReco: half-ladders in state -1: " << nstate[0] << ", 0: " << nstate[1] << ", +1: " << nstate[2] << ", not known: " << nstate[3] << std::endl;
  std::cout << "InttRepairReco: hits " << m_nhit << ", of half-ladders with no state " << m_nunknown << std::endl;
  std::cout << "InttRepairReco: bit shift changed FPHX_BCO or strobe of " << m_nretimed << ", dropped " << m_nedge << " at the event edge and "
            << m_nlost << " with a repeated chip/channel part" << std::endl;
  std::cout << "InttRepairReco: hits after the strobe header: moved " << m_nmoved << " (FPHX_BCO restored " << m_nrestored << "), by rule 1-4: "
            << m_nrule[1] << " " << m_nrule[2] << " " << m_nrule[3] << " " << m_nrule[4] << std::endl;
  std::cout << "InttRepairReco: repeated FPHX_BCO removal " << m_remove_repeated_bco << ", removed " << m_nrm_value << " hits at a repeated FPHX_BCO and " << m_nrm_all
            << " hits with all hits of their half-ladder" << std::endl;
  for (int hl = 0; hl < NHL; hl++)
  {
    if (m_ev_rep[hl] == 0)
    {
      continue;
    }
    std::cout << "InttRepairReco: repeated FPHX_BCO, server " << hl / NFEE << " FEE " << hl % NFEE << ": repeated FPHX_BCO in " << m_ev_rep[hl] << " of "
              << m_nevent << " events (FPHX_BCO:events";
    for (int g = 0; g < 128; g++)
    {
      if (m_ev_value[hl][g] > 0)
      {
        std::cout << " " << g << ":" << m_ev_value[hl][g];
      }
    }
    std::cout << "), all hits removed in " << m_ev_all[hl] << " events" << std::endl;
  }
  return Fun4AllReturnCodes::EVENT_OK;
}
