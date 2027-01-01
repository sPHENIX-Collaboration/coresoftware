#ifndef PHOOL_PHIOMANAGER_H
#define PHOOL_PHIOMANAGER_H

//  Declaration of class PHIOManager
//  Purpose: Abstract base class for file IO
//  Author: Matthias Messer

#include <cstddef>
#include <cstdint>
#include <string>

class PHCompositeNode;

class PHIOManager
{
 public:
  virtual ~PHIOManager() = default;

 public:
  const std::string &getFilename() const { return filename; }
  size_t getEventNumber() const { return eventNumber; }
  void setEventNumber(const size_t evno)
  {
    eventNumber = evno;
    return;
  }
  virtual uint64_t Verbosity() const { return m_Verbosity; }
  virtual void Verbosity(const uint64_t ival) { m_Verbosity = ival; }
  virtual void closeFile() = 0;
  virtual bool write(PHCompositeNode *) = 0;
  virtual void print() const = 0;

 protected:
  PHIOManager() = default;
  uint64_t m_Verbosity{0};
  size_t eventNumber{0};
  std::string filename;
};

#endif
