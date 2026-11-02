#ifndef SEPDMIPCALIB_SEPDSLOPERESCUE_H
#define SEPDMIPCALIB_SEPDSLOPERESCUE_H

#include <fun4all/SubsysReco.h>

#include <string>
#include <utility>
#include <vector>

class PHCompositeNode;

class SEpdSlopeRescue : public SubsysReco
{
 public:
  SEpdSlopeRescue(const std::string &name = "SEpdSlopeRescue");
  ~SEpdSlopeRescue() override = default;

  int Init(PHCompositeNode *topNode) override;
  int process_event(PHCompositeNode *topNode) override;
  int End(PHCompositeNode *topNode) override;

  // Configuration setters — call before registerSubsystem().
  void SetRunNumber(int run) { m_runNumber = run; }
  void SetFitterOutputPath(const std::string &p) { m_fitterOutputPath = p; }
  void SetMergedHistogramsPath(const std::string &p) { m_mergedHistogramsPath = p; }
  void SetNmipCalibOutputPath(const std::string &p) { m_nmipCalibOutputPath = p; }
  void SetBadChannelsOutputPath(const std::string &p) { m_badChannelsOutputPath = p; }
  void SetManifestOutputPath(const std::string &p) { m_manifestOutputPath = p; }
  void SetDirectPeakTolerance(double tol) { m_directPeakTolerance = tol; }
  void SetRescue(bool rescue) { m_rescue = rescue; }
  void SetProvenance(const std::string &key, const std::string &value);

 private:
  int m_runNumber = 0;
  std::string m_fitterOutputPath;
  std::string m_mergedHistogramsPath;
  std::string m_nmipCalibOutputPath;
  std::string m_badChannelsOutputPath;
  std::string m_manifestOutputPath;
  double m_directPeakTolerance = 0.05;
  bool m_rescue = true;
  std::vector<std::pair<std::string, std::string>> m_provenance;
};

#endif  // SEPDMIPCALIB_SEPDSLOPERESCUE_H
