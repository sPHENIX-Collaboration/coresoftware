#ifndef INTTWORDSHIFT_H
#define INTTWORDSHIFT_H

#include <cstdint>
#include <map>
#include <string>
#include <vector>

class InttWordShift
{
 public:
  struct Result
  {
    std::vector<unsigned int> corrected;
    int end_here = 0;  
    int last_hit = -1;
  };

  InttWordShift() = default;
  ~InttWordShift() = default;

  bool LoadCDB(const std::string& filename);

  Result Process(int packet_id, int fee, const std::vector<unsigned int>& raw) const;

 private:
  struct Period
  {
    uint64_t begin_bco = 0;
    uint64_t end_bco = 0;
    int shift = 0;
  };

  struct HitLocation
  {
    size_t index = 0;
    uint64_t bco = 0;
  };

  using Config = std::map<int, std::map<int, std::vector<Period>>>;

  Config m_config;

  int GetShift(int packet_id, int fee, uint64_t bco) const;

  static uint64_t CalcBCO(unsigned int header, unsigned int bco_word);

  static std::vector<HitLocation> FindHits(const std::vector<unsigned int>& raw);

  static unsigned int ShiftHit(unsigned int current, unsigned int next, int shift);
};

#endif