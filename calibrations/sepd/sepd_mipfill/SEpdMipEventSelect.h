#ifndef SEPDMIPEVENTSELECT_H
#define SEPDMIPEVENTSELECT_H

#include <fun4all/SubsysReco.h>

#include <cstdint>
#include <string>

class PHCompositeNode;
class TDirectory;
class TH1D;

// Event selection for the sEPD MIP calibration. Register it AFTER MbdReco / GlobalVertexReco
// (and CentralityReco if the centrality cut is used) and BEFORE the sEPD CaloTowerBuilder:
// events that fail return ABORTEVENT, so their waveforms are never fitted.
//
// Cuts, in this order (each can be switched off):
//   1. GL1 scaled trigger vector & mask != 0      (SetTriggerMask, default bits 10-15 = 0xfc00)
//   2. centrality: integer percent ic = lround(100 * mbd_NS centile), lo <= ic <= hi
//      (SetCentralityRange(lo, hi) in percent, both ends included; SetUseCentrality(false) for pp)
//   3. |MBD t0| <= cut                            (SetMbdT0Cut, default 2.5 ns; < 0 = off)
//   4. |z| <= cut of the first GlobalVertexMap vertex (SetVertexZCut, default 10 cm; < 0 = off)
// The centile comes in steps of 0.01, so the integer cut avoids float edge effects at the limits
// (a float 0.70 is below the double 0.70). hCentCheck counts centiles off the 0.01 grid (should be 0).
class SEpdMipEventSelect : public SubsysReco
{
 public:
  explicit SEpdMipEventSelect(const std::string &name = "SEpdMipEventSelect");
  ~SEpdMipEventSelect() override;
  // owns its histograms: no copies or moves
  SEpdMipEventSelect(const SEpdMipEventSelect &) = delete;
  SEpdMipEventSelect &operator=(const SEpdMipEventSelect &) = delete;
  SEpdMipEventSelect(SEpdMipEventSelect &&) = delete;
  SEpdMipEventSelect &operator=(SEpdMipEventSelect &&) = delete;

  int Init(PHCompositeNode *topNode) override;
  int process_event(PHCompositeNode *topNode) override;
  int End(PHCompositeNode *topNode) override;

  void SetTriggerMask(uint64_t mask) { m_triggerMask = mask; }  // 0 = no trigger requirement
  void SetUseCentrality(bool use) { m_useCentrality = use; }
  void SetCentralityRange(int lo, int hi)
  {
    m_centLo = lo;
    m_centHi = hi;
    m_useCentrality = true;
  }
  void SetMbdT0Cut(double cut) { m_mbdT0Cut = cut; }
  void SetVertexZCut(double cut) { m_vertexZCut = cut; }

  // integer centile of the current event (-1 if not available); valid after process_event
  int CurrentCentile() const { return m_icent; }
  // event counts: 0 read, 1 trigger, 2 centrality, 3 MBD t0, 4 vertex (= selected)
  TH1D *EventCounts() const { return hNev; }
  // write hNev, hCent, hCentCheck into dir (called by SEpdMipCalib::End, into the spectra file)
  void WriteHistograms(TDirectory *dir) const;
  std::string Description() const;

 private:
  uint64_t m_triggerMask{0xfc00ULL};
  bool m_useCentrality{false};
  int m_centLo{0};
  int m_centHi{100};
  double m_mbdT0Cut{2.5};
  double m_vertexZCut{10.0};

  int m_icent{-1};
  int m_warnGl1{0};
  TH1D *hNev{nullptr};
  TH1D *hCent{nullptr};
  TH1D *hCentCheck{nullptr};
};

#endif
