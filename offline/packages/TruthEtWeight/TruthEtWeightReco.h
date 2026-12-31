#ifndef TRUTHETWEIGHT_TRUTHETWEIGHTRECO_H
#define TRUTHETWEIGHT_TRUTHETWEIGHTRECO_H

#include <fun4all/SubsysReco.h>

#include <memory>
#include <string>

class PHCompositeNode;
class PHG4TruthInfoContainer;
class TH1;

// Puts the truth ET weight of each MC event on the node TruthEtWeightInfo.
// Ncoll = 0: weight 0. Ncoll > 0 and truth ET = 0: weight 1.
// Needs the nodes G4TruthInfo and EventHeader.
class TruthEtWeightReco : public SubsysReco
{
 public:
  explicit TruthEtWeightReco(const std::string &name = "TruthEtWeightReco");
  ~TruthEtWeightReco() override;

  // file with the histogram h_truth_et_weight (weight vs HIJING truth ET)
  void set_weight_file(const std::string &file) { m_weight_file = file; }

  int InitRun(PHCompositeNode *topNode) override;
  int process_event(PHCompositeNode *topNode) override;

 private:
  static double get_hijing_truth_et(PHG4TruthInfoContainer *truthinfo);

  std::string m_weight_file;
  std::unique_ptr<TH1> m_hist;
};

#endif
