// Tell emacs that this is a C++ source
//  -*- C++ -*-.
#ifndef CALOTOWERCALIB_H
#define CALOTOWERCALIB_H

#include "CaloTowerDefs.h"

#include <calobase/TowerInfoContainer.h>  // for TowerInfoContainer, TowerIn...

#include <fun4all/SubsysReco.h>

#include <iostream>
#include <string>
#include <vector>

class CDBTTree;
class PHCompositeNode;
class TowerInfoContainer;

class CaloTowerCalib : public SubsysReco
{
 public:
  CaloTowerCalib(const std::string &name = "CaloTowerCalib");

  ~CaloTowerCalib() override;

  int InitRun(PHCompositeNode *topNode) override;
  int process_event(PHCompositeNode *topNode) override;
  void CreateNodeTree(PHCompositeNode *topNode);

  void set_detector_type(CaloTowerDefs::DetectorSystem dettype)
  {
    m_dettype = dettype;
    return;
  }
  void setCalibName(const std::string &name)
  {
    m_calibName = name;
    m_overrideCalibName = 1;
    return;
  }
  void setFieldName(const std::string &name)
  {
    m_fieldname = name;
    m_overrideFieldName = 1;
    return;
  }
  void set_inputNodePrefix(const std::string &name)
  {
    m_inputNodePrefix = name;
    return;
  }
  void set_outputNodePrefix(const std::string &name)
  {
    m_outputNodePrefix = name;
    return;
  }

  void set_directURL(const std::string &url)
  {
    m_giveDirectURL = true;
    m_directURL = url;
  }

  void set_directURL_timecalib(const std::string &url)
  {
    m_giveDirectURL_time = true;
    m_directURL_time = url;
  }

  void set_directURL_ZScrosscalib(const std::string &url)
  {
    m_giveDirectURL_ZScrosscalib = true;
    m_directURL_ZScrosscalib = url;
  }

  void set_directURL_ZScrosscalibT0(const std::string &url)
  {
    m_giveDirectURL_ZScrosscalibT0 = true;
    m_directURL_ZScrosscalibT0 = url;
  }

  void set_directURL_ZSNegEnergyCut(const std::string &url)
  {
    m_giveDirectURL_ZSNegEnergyCut = true;
    m_directURL_ZSNegEnergyCut = url;
  }

  // flag ZS towers with calibrated energy below the CDB cut of this detector as isBadChi2
  void set_doZSNegEnergyCut(bool doCut)
  {
    m_doZSNegEnergyCut = doCut;
  }

  void set_doZScrosscalib(bool doZScrosscalib)
  {
    m_doZScrosscalib = doZScrosscalib;
  }

  void set_doZScrosscalibT0(bool doZScrosscalibT0)
  {
    m_doZScrosscalibT0 = doZScrosscalibT0;
  }

  void set_dotimecalib(bool dotimecalib)
  {
    m_dotimecalib = dotimecalib;
  }

  void set_doCalibOnly(bool docalib = true)
  {
    if (docalib)
    {
      m_dotimecalib = false;
      m_doZScrosscalib = false;
    }
  }

  void set_doAbortNoEnergyCalib(bool doAbort = true)
  {
    m_doAbortNoEnergyCalib = doAbort;
    return;
  }

  void set_doAbortNoTimeCalib(bool doAbort = true)
  {
    m_doAbortNoTimeCalib = doAbort;
    return;
  }

  void set_doAbortNoZSCalib(bool doAbort = true)
  {
    m_doAbortNoZSCalib = doAbort;
    return;
  }

  void set_doAbortMissingCalib(bool doAbort = true)
  {
    m_doAbortNoEnergyCalib = doAbort;
    m_doAbortNoTimeCalib = doAbort;
    m_doAbortNoZSCalib = doAbort;
    return;
  }

  void set_use_TowerInfov2(bool use) { m_use_TowerInfov2 = use; }

  void set_doNegEnergyThreshold(bool do_threshold)
  {
    m_doNegEnergyThreshold = do_threshold;
  }

  void set_negEnergyThreshold(float threshold)
  {
    m_negEnergyThreshold = threshold;
  }

  float get_negEnergyThreshold() const { return m_negEnergyThreshold; }
  bool get_doNegEnergyThreshold() const { return m_doNegEnergyThreshold; }

 private:
  CaloTowerDefs::DetectorSystem m_dettype;

  std::string m_detector;
  TowerInfoContainer::DETECTOR m_DETECTOR;
  std::string m_fieldname;
  std::string m_calibName;
  std::string m_fieldname_time;
  std::string m_calibName_time;
  std::string m_fieldname_ZScrosscalib;
  std::string m_fieldname_ZScrosscalib_minus5;
  std::string m_fieldname_ZScrosscalib_main;
  std::string m_fieldname_ZScrosscalib_plus5;
  std::string m_calibName_ZScrosscalib;
  std::string m_calibName_ZScrosscalibT0;
  bool m_overrideCalibName{false};
  bool m_overrideFieldName{false};
  std::string m_inputNodePrefix{"TOWERS_"};
  std::string m_outputNodePrefix{"TOWERINFO_CALIB_"};
  std::string RawTowerNodeName;
  std::string CalibTowerNodeName;

  bool m_use_TowerInfov2 = 0;

  bool m_giveDirectURL = false;
  std::string m_directURL = "";

  bool m_giveDirectURL_time = false;
  std::string m_directURL_time = "";
  bool m_dotimecalib = true;

  bool m_giveDirectURL_ZScrosscalib = false;
  std::string m_directURL_ZScrosscalib = "";
  bool m_giveDirectURL_ZScrosscalibT0 = false;
  std::string m_directURL_ZScrosscalibT0;
  bool m_doZScrosscalib = true;
  bool m_doZScrosscalibT0 = true;
  bool m_has_ZScrosscalibT0 = false;

  bool m_doAbortNoEnergyCalib{false};
  bool m_doAbortNoTimeCalib{false};
  bool m_doAbortNoZSCalib{false};

  bool m_doNegEnergyThreshold{true};
  float m_negEnergyThreshold{-2.0F}; /*GeV*/
  bool m_apply_neg_energy_threshold{false};

  bool m_doZSNegEnergyCut{true};
  bool m_giveDirectURL_ZSNegEnergyCut{false};
  std::string m_directURL_ZSNegEnergyCut;
  std::string m_calibName_ZSNegEnergyCut{"CALO_ZSNegEnergyCut"};
  bool m_apply_ZSNegEnergyCut{false};
  float m_ZSNegEnergyCut{0.0F}; /*GeV, from the CDB*/

  CDBTTree *cdbttree = nullptr;
  CDBTTree *cdbttree_time = nullptr;
  CDBTTree *cdbttree_ZScrosscalib = nullptr;

  enum class BunchT0
  {
    OUT_OF_RANGE = 0,
    MINUS5,
    MAIN,
    PLUS5
  };

  BunchT0 getBunchT0(PHCompositeNode *topNode) const;
  void LoadCalib(PHCompositeNode *topNode);
  void LoadZSNegEnergyCut();

  struct CDBInfo
  {
    float calibconst{0};
    float crosscalibconst{0};
    float crosscalibconst_minus5{0};
    float crosscalibconst_main{0};
    float crosscalibconst_plus5{0};
    float meantime{0};
  };

  std::vector<CDBInfo> m_cdbInfo_vec;
};

#endif  // CALOTOWERBUILDER_H
