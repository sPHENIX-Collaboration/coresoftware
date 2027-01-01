#ifndef HIJINGCALOETWEIGHT_HIJINGCALOETWEIGHTRECO_H
#define HIJINGCALOETWEIGHT_HIJINGCALOETWEIGHTRECO_H

#include <fun4all/SubsysReco.h>

#include <memory>
#include <string>

class PHCompositeNode;
class PHG4TruthInfoContainer;
class TH1;

// Event weight that makes the calo ET of HIJING events match data.
// It is looked up from the HIJING truth ET and put on the node HijingCaloEtWeightInfo.
// Ncoll = 0: weight 0. Ncoll > 0 and truth ET = 0: weight 1.
// Needs the nodes G4TruthInfo and EventHeader.
class HijingCaloEtWeightReco : public SubsysReco
{
 public:
  explicit HijingCaloEtWeightReco(const std::string &name = "HijingCaloEtWeightReco");
  ~HijingCaloEtWeightReco() override;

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
