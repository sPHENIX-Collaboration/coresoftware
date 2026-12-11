// Tell emacs that this is a C++ source
//  -*- C++ -*-.
#ifndef JETBASE_JETINSITUCALIB_H
#define JETBASE_JETINSITUCALIB_H

#include <fun4all/SubsysReco.h>

#include <string>

class PHCompositeNode;
class TF1;
class TGraph;

// In-situ JES calibration of data jets (gamma+jet balance). Each jet of the input node gets
//   pt_insitu      = pt_calib / pa(pt_calib)
//   pt_insitu_up   = pt_calib / pa_low(pt_insitu)    (pa - total uncertainty: jet pT up)
//   pt_insitu_down = pt_calib / pa_high(pt_insitu)   (pa + total uncertainty: jet pT down)
// i.e. pa at the calibrated pT and its uncertainty at the in-situ corrected pT, both clamped to the
// range of the uncertainty band (the edge values are used outside it).
// The CDB payload "JES_Insitu" is a ROOT file with, per jet radius R = 0.<r>,
//   TF1    fJES_pa_R0<r>                       pa versus jet pT
//   TGraph gJES_pa_low_R0<r>, gJES_pa_high_R0<r>  pa -/+ total uncertainty versus jet pT
// and is read in each InitRun. If no payload is found, or it has no entry for the radius, a warning
// is printed and pt_insitu = pt_insitu_up = pt_insitu_down = pt_calib. The same fallback is used if the
// band has no common pT range, and for a single jet whose pa, pa_low or pa_high is not finite and positive.
// The input node must be a JetContainerv3 whose jets carry pt_calib (JetCalib run in place).
// Data only: in simulation (a G4TruthInfo or PHHepMCGenEventMap node on the tree) the module does
// nothing and pt_insitu* stay NaN; simulated jets get the JER smearing (JetSmear) instead.
class JetInsituCalib : public SubsysReco
{
 public:
  explicit JetInsituCalib(const std::string &name = "JetInsituCalib");
  ~JetInsituCalib() override;

  int InitRun(PHCompositeNode *topNode) override;
  int process_event(PHCompositeNode *topNode) override;

  // Required: node name and jet radius have no defaults and must be set.
  void set_InputCalibNode(const std::string &inputNode) { m_inputCalibNode = inputNode; }
  void set_JetRadius(float radius) { jet_radius = radius; }

  void set_CalibFile(const std::string &path) { m_calibFileOverride = path; }  // local file override (default: CDB)

 private:
  static std::string fetchCalibDir(const char *calibType);
  static bool isSimulation(PHCompositeNode *topNode);
  void clearCalib();
  void initInsitu();
  double evalPa(double pt_calib, double &paLow, double &paHigh) const;
  static bool validPa(double pa, double paLow, double paHigh);

  std::string m_inputCalibNode;
  std::string m_calibFileOverride;  // if set, read this file instead of the CDB payload
  float jet_radius{-1};             // jet radius (required, no default)
  int m_rIndex{0};                  // 10 * jet radius (object names)
  bool m_isSim{false};              // simulation: module does nothing
  bool m_doInsitu{false};           // payload loaded: apply it (else pt_insitu* = pt_calib)
  bool m_checkedInput{false};       // input node type / pt_calib checked (first event)
  long m_nBadPa{0};                 // jets this run with no valid pa (given pt_calib)

  // owned clones, detached from the payload file
  TF1 *m_fPa{nullptr};
  TGraph *m_gPaLow{nullptr};
  TGraph *m_gPaHigh{nullptr};
  double m_ptMin{0};  // range of the uncertainty band (pT is clamped to it)
  double m_ptMax{0};
};

#endif  // JETBASE_JETINSITUCALIB_H
