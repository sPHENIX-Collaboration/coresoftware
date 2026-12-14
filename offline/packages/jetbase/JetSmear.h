// Tell emacs that this is a C++ source
//  -*- C++ -*-.
#ifndef JETBASE_JETSMEAR_H
#define JETBASE_JETSMEAR_H

#include <fun4all/SubsysReco.h>

#include <cstdint>
#include <string>
#include <utility>
#include <vector>

class PHCompositeNode;
class JetContainer;
class Jet;
class TH1;

// In-situ JER smearing of simulated jets. Reco jets with pt_calib > set_MinRecoPt are matched to truth jets
// (greedy, smallest dR first, dR < set_dRCut) and each matched jet gets
//   pt_smear = pt_calib + N(0,1) * smear(pT_truth) * pT_truth
// with smear(pT) the fractional extra resolution from the CDB "JERSmear" payload (a CDBHistos file)
// (h_jer_smear_r0<R>_{EMfracJES,legacyJES}_{nominal,sysup,sysdown}). The nominal, sysup and sysdown
// values are all filled (pt_smear, pt_smear_up, pt_smear_down). Jets that are not smeared (unmatched, or
// E <= 0) get pt_smear = pt_smear_up = pt_smear_down = pt_calib.
// The calib node must be a JetContainerv3 whose jets carry pt_calib (JetCalib run in place).
class JetSmear : public SubsysReco
{
 public:
  explicit JetSmear(const std::string &name = "JetSmear");
  ~JetSmear() override;

  // Owns the cloned histograms, so it is neither copyable nor movable.
  JetSmear(const JetSmear &) = delete;
  JetSmear &operator=(const JetSmear &) = delete;
  JetSmear(JetSmear &&) = delete;
  JetSmear &operator=(JetSmear &&) = delete;

  int InitRun(PHCompositeNode * /*topNode*/) override;
  int process_event(PHCompositeNode *topNode) override;

  // Required: node names and jet radius have no defaults and must be set.
  void set_InputTruthNode(const std::string &inputNode) { m_inputTruthNode = inputNode; }
  void set_InputCalibNode(const std::string &inputNode) { m_inputCalibNode = inputNode; }
  void set_JetRadius(float radius) { jet_radius = radius; }
  // Method selection: true (default) = EMfrac calibration, false = legacy calibration.
  void set_UseEMfracCalib(bool use) { m_useEMfracCalib = use; }

  // true = smear unmatched reco jets using their own calibrated pT; false (default) = leave them unsmeared.
  void set_SmearUnmatchedReco(bool smear) { m_smear_unmatched_reco = smear; }

  // Truth matching. Only reco jets with pt_calib > minRecoPt (default 3 GeV) take part, so soft reco fragments
  // cannot take the truth match of a hard jet; jets below it are treated as unmatched. A reco-truth pair
  // matches if dR < dRCut (default 1.0).
  void set_MinRecoPt(float pt) { m_minRecoPt = pt; }
  void set_dRCut(float dr) { dr_cut = dr; }

  // Smearing seed: each jet's random draw is a hash of the exact (pT, eta, phi) of its matched truth jet
  // (unmatched reco jets, if smeared: of the reco jet itself) and the jet radius. It is reproducible,
  // independent of file names, run/event numbers and job splitting, different between events of any file or
  // sample, and uncorrelated between cone sizes. nominal/sysup/sysdown use the same draw per jet and only the
  // width changes. A non-zero seed offset gives a statistically independent replica of the smearing.
  void set_SeedOffset(int offset) { m_seedOffset = offset; }

  void set_CalibFile(const std::string &path) { m_calibFileOverride = path; }  // local CDBHistos file override (default: CDB)

 private:
  static std::string fetchCalibDir(const char *calibType);
  static double getDR(Jet *j1, Jet *j2);
  int initSmearing();
  void match_reco_truth();
  void smear_reco_jets();
  static uint64_t splitmix64(uint64_t x);
  static constexpr uint32_t kTruthKey = 1;  // seed keyed on the matched truth jet
  static constexpr uint32_t kRecoKey = 2;   // seed keyed on the (unmatched) reco jet
  double jetGaus(const Jet *key_jet, uint32_t key_type) const;

  std::vector<Jet *> m_calib_jets;
  std::vector<Jet *> m_truth_jets;
  std::vector<std::pair<Jet *, Jet *>> m_matched_jets;  // (truth or nullptr, reco), in m_calib_jets order

  // Input.
  std::string m_inputCalibNode;
  std::string m_inputTruthNode;

  JetContainer *m_calib_jetcontainer{nullptr};
  JetContainer *m_truth_jetcontainer{nullptr};

  std::string m_calibFileOverride;  // if set, read this file instead of the CDB payload
  float jet_radius{-1};             // jet radius (required, no default)
  int m_rIndex{0};                  // 10 * jet radius (histogram name and seed)
  float dr_cut{1.0};                // truth matching: dR < dr_cut
  float m_minRecoPt{3.0};           // truth matching: reco pt_calib > m_minRecoPt [GeV]
  bool m_useEMfracCalib{true};      // true = EMfrac calibration (default), false = legacy calibration
  bool m_smear_unmatched_reco{false};
  int m_seedOffset{0};             // mixed into every jet seed (0 = default smearing)

  std::vector<TH1 *> m_JerSmearBand = std::vector<TH1 *>(3, nullptr);  // nominal, sysup, sysdown; owned clones
};

#endif  // JETBASE_JETSMEAR_H
