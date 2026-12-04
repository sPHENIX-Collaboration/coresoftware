#include "TriggerRunInfov2.h"

#include <phool/phool.h>

void TriggerRunInfov2::setGl1pTrigbit(int gl1p_index, int trigbit)
{
  if (!(gl1p_index >= 0 && gl1p_index < 16))
  {
    std::cout << PHWHERE << "Index out of bounds: " << gl1p_index << std::endl;
    return;
  }

  gl1p_switchyard[gl1p_index] = trigbit;

  return;
}

int TriggerRunInfov2::getGl1pIndexByBit(int triggerbit) const
{
  for (int i = 0; i < 16; ++i)
  {
    if (gl1p_switchyard[i] == triggerbit)
    {
      return i;
    }
  }
  std::cout << PHWHERE << "Trigger bit not in gl1p switchyard!" << std::endl;
  return -1;
}
