// Tell emacs that this is a C++ source
//  -*- C++ -*-.
#ifndef EPD_EPDRECO_H
#define EPD_EPDRECO_H

//===========================================================
/// \author Ejiro Umaka
//===========================================================

// EpdReco = CaloTowerCalib for the sEPD + the sEPD geometry node.
// The calibration step (TOWERS_SEPD -> TOWERINFO_CALIB_SEPD) is done entirely by CaloTowerCalib:
//   energy (nMIP) = ADC * constant, constant = 1/MPV per tower,
//   CDB domain SEPD_calib_ADC_to_ETower (field SEPD_calib_ADC_to_ETower), keyed by the tower key,
//   fallback SEPD_calib_ADC_to_ETower_default, set_directURL(), set_doAbortNoEnergyCalib(),
//   raw status bits copied, constant 0 -> isNoCalib.
// No time calibration and no ZS cross calibration for the sEPD.
// Bad towers (isHot) come from CaloTowerStatus (SEPD), which must run before EpdReco.

#include <caloreco/CaloTowerCalib.h>

#include <array>
#include <string>  // for string

class PHCompositeNode;

class EpdReco : public CaloTowerCalib
{
 public:
  explicit EpdReco(const std::string &name = "EpdReco");
  int InitRun(PHCompositeNode *topNode) override;

 private:
  int FillGeometry(PHCompositeNode *topNode);
  float GetTilePhi(int thisphi);
  float GetTilePhi0(int thisphi0);
  static float GetTileR(int thisr);
  static float GetTileZ(int thisz);
  void FillTilePhiArray();
  void FillTilePhi0Array();

  std::string m_Detector{"SEPD"};

  std::array<float, 24> tilephi{};
  std::array<float, 12> tilephi0{};
};

#endif  // EPD_EPDRECO_H
