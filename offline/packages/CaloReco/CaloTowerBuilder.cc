#include "CaloTowerBuilder.h"
#include "CaloTowerDefs.h"

#include <calobase/TowerInfo.h>
#include <calobase/TowerInfoContainer.h>
#include <calobase/TowerInfoContainerSimv1.h>
#include <calobase/TowerInfoContainerSimv2.h>
#include <calobase/TowerInfoContainerv1.h>
#include <calobase/TowerInfoContainerv2.h>
#include <calobase/TowerInfoContainerv5.h>
#include <calobase/TowerInfoContainerv4.h>
#include <calobase/TowerInfoDefs.h>

#include <ffarawobjects/CaloPacket.h>

#include <cdbobjects/CDBTTree.h>  // for CDBTTree

#include <ffamodules/CDBInterface.h>

#include <fun4all/Fun4AllReturnCodes.h>
#include <fun4all/SubsysReco.h>  // for SubsysReco

#include <phool/PHCompositeNode.h>
#include <phool/PHIODataNode.h>    // for PHIODataNode
#include <phool/PHNode.h>          // for PHNode
#include <phool/PHNodeIterator.h>  // for PHNodeIterator
#include <phool/PHObject.h>        // for PHObject
#include <phool/getClass.h>
#include <phool/recoConsts.h>

#include <Event/Event.h>
#include <Event/EventTypes.h>
#include <Event/packet.h>

#include <TSystem.h>

#include <climits>
#include <cmath>
#include <iostream>  // for operator<<, endl, basic...
#include <memory>    // for allocator_traits<>::val...
#include <variant>
#include <vector>  // for vector

//____________________________________________________________________________..
CaloTowerBuilder::CaloTowerBuilder(const std::string &name)
  : SubsysReco(name)
  , WaveformProcessing(new CaloWaveformProcessing())
{
}

//____________________________________________________________________________..
CaloTowerBuilder::~CaloTowerBuilder()
{
  delete cdbttree;
  delete cdbttree_tbt_zs;
  delete cdbttree_sepd_map;
  delete WaveformProcessing;
}

//____________________________________________________________________________..
int CaloTowerBuilder::InitRun(PHCompositeNode *topNode)
{
  WaveformProcessing->set_processing_type(_processingtype);
  WaveformProcessing->set_softwarezerosuppression(m_bdosoftwarezerosuppression, m_nsoftwarezerosuppression);
  if (m_setTimeLim)
  {
    WaveformProcessing->set_timeFitLim(m_timeLim_low, m_timeLim_high);
  }
  if (m_dobitfliprecovery)
  {
    WaveformProcessing->set_bitFlipRecovery(m_dobitfliprecovery);
  }

  // Set functional fit parameters
  if (_processingtype == CaloWaveformProcessing::FUNCFIT)
  {
    WaveformProcessing->set_funcfit_type(m_funcfit_type);
    WaveformProcessing->set_powerlaw_params(m_powerlaw_power, m_powerlaw_decay);
    WaveformProcessing->set_doubleexp_params(m_doubleexp_power, m_doubleexp_peaktime1, m_doubleexp_peaktime2, m_doubleexp_ratio);
    WaveformProcessing->set_fixed_tau(m_fixtau);
    WaveformProcessing->set_pileup_check(m_pileup_minheight, m_pileup_frac, m_pileup_floor, m_pileup_mode);
  }

  if (m_dettype == CaloTowerDefs::CEMC)
  {
    m_detector = "CEMC";
    m_packet_low = 6001;
    m_packet_high = 6128;
    m_nchannels = 192;
    WaveformProcessing->set_template_name("CEMC_TEMPLATE");
    if (_processingtype == CaloWaveformProcessing::NONE)
    {
      WaveformProcessing->set_processing_type(CaloWaveformProcessing::TEMPLATE);
    }

    //===============
    // conditions DB flags
    //===============

    m_calibName = "cemc_adcskipmask";

    m_fieldname = "adcskipmask";

    calibdir = CDBInterface::instance()->getUrl(m_calibName);
    if (calibdir.empty())
    {
      std::cout << PHWHERE << "ADC Skip mask not found in CDB, not even in the default... " << std::endl;
      exit(1);
    }
    cdbttree = new CDBTTree(calibdir);
  }
  else if (m_dettype == CaloTowerDefs::HCALIN)
  {
    m_packet_low = 7001;
    m_packet_high = 7008;
    m_detector = "HCALIN";
    m_nchannels = 192;
    WaveformProcessing->set_template_name("IHCAL_TEMPLATE");
    // channel indices of the swapped tower pairs (see m_ihcal_swap_pairs)
    m_ihcal_swap_map.clear();
    for (const auto &pair : m_ihcal_swap_pairs)
    {
      const int cha = TowerInfoDefs::decode_hcal(TowerInfoDefs::encode_hcal(pair[0], pair[1]));
      const int chb = TowerInfoDefs::decode_hcal(TowerInfoDefs::encode_hcal(pair[0], pair[2]));
      m_ihcal_swap_map[cha] = chb;
      m_ihcal_swap_map[chb] = cha;
    }
    if (_processingtype == CaloWaveformProcessing::NONE)
    {
      WaveformProcessing->set_processing_type(CaloWaveformProcessing::TEMPLATE);
    }
  }
  else if (m_dettype == CaloTowerDefs::HCALOUT)
  {
    m_detector = "HCALOUT";
    m_packet_low = 8001;
    m_packet_high = 8008;
    m_nchannels = 192;
    WaveformProcessing->set_template_name("OHCAL_TEMPLATE");
    if (_processingtype == CaloWaveformProcessing::NONE)
    {
      WaveformProcessing->set_processing_type(CaloWaveformProcessing::TEMPLATE);
    }
  }
  else if (m_dettype == CaloTowerDefs::SEPD)
  {
    m_detector = "SEPD";
    m_packet_low = 9001;
    m_packet_high = 9006;
    m_nchannels = 128;
    WaveformProcessing->set_template_name("SEPD_TEMPLATE");
    if (_processingtype == CaloWaveformProcessing::NONE)
    {
      WaveformProcessing->set_processing_type(CaloWaveformProcessing::TEMPLATE);  // default the EPD to fast processing
    }

    // the empty channel in packet 9001 depends on the run period (see skipChannel)
    m_runnumber = recoConsts::instance()->get_IntFlag("RUNNUMBER");

    m_calibName = "SEPD_CHANNELMAP2";
    m_fieldname = "epd_channel_map2";

    calibdir = CDBInterface::instance()->getUrl(m_calibName);

    if (calibdir.empty())
    {
      std::cout << PHWHERE << "No sEPD mapping file for domain " << m_calibName << " found" << std::endl;
      exit(1);
    }

    cdbttree_sepd_map = new CDBTTree(calibdir);
  }
  else if (m_dettype == CaloTowerDefs::ZDC)
  {
    m_detector = "ZDC";
    m_packet_low = 12001;
    m_packet_high = 12001;
    m_nchannels = 128;
    if (_processingtype == CaloWaveformProcessing::NONE)
    {
      WaveformProcessing->set_processing_type(CaloWaveformProcessing::FAST);  // default the ZDC to fast processing
    }
    // fixed FermiExp decay times (SMD strips) from the CDB, unless a map was given with set_fixed_tau
    if (_processingtype == CaloWaveformProcessing::FUNCFIT && m_fixtau_cdb && m_fixtau.empty())
    {
      const std::string tauurl = m_fixtau_url.empty() ? CDBInterface::instance()->getUrl(m_fixtau_domain) : m_fixtau_url;
      if (tauurl.empty())
      {
        std::cout << PHWHERE << " fixed decay times " << m_fixtau_domain << " not found in the CDB, tau stays free" << std::endl;
      }
      else
      {
        CDBTTree tautree(tauurl);
        std::map<int, double> fixtau;
        for (int ich = 0; ich < m_nchannels; ++ich)
        {
          const double tau = tautree.GetDoubleValue(ich, "tau");
          if (std::isfinite(tau) && tau > 0)
          {
            fixtau[ich] = tau;
          }
        }
        WaveformProcessing->set_fixed_tau(fixtau);
        std::cout << PHWHERE << " fixed decay time for " << fixtau.size() << " channels from " << tauurl << std::endl;
      }
    }
  }
  WaveformProcessing->initialize_processing();
  if (m_dotbtszs)
  {
    cdbttree_tbt_zs = new CDBTTree(m_zsURL);
  }

  CreateNodeTree(topNode);
  return Fun4AllReturnCodes::EVENT_OK;
}

int CaloTowerBuilder::process_sim()
{
  std::vector<std::vector<float>> waveforms;

  for (int ich = 0; ich < (int) m_CalowaveformContainer->size(); ich++)
  {
    TowerInfo *towerinfo = m_CalowaveformContainer->get_tower_at_channel(ich);
    std::vector<float> waveform;
    int n_sample = towerinfo->get_nsample();
    waveform.reserve(n_sample);
    bool fillwaveform = true;
    // get key
    if (m_dotbtszs)
    {
      unsigned int key = m_CalowaveformContainer->encode_key(ich);
      int zs_threshold = cdbttree_tbt_zs->GetIntValue(key, m_zs_fieldname);
      int pre = towerinfo->get_waveform_value(0);
      // by default we have 12 samples, we never ran 6 - if someone botches this that badly
      // the code will crash here
      int post = towerinfo->get_waveform_value(6);
      if ((post - pre) <= zs_threshold)
      {
        // zero suppressed
        fillwaveform = false;
        waveform.push_back(pre);
        waveform.push_back(post);
      }
    }
    if (fillwaveform)
    {
      for (int samp = 0; samp < n_sample; samp++)
      {
        waveform.push_back(towerinfo->get_waveform_value(samp));
      }
    }
    waveforms.push_back(waveform);
    waveform.clear();
  }

  std::vector<std::vector<float>> processed_waveforms = WaveformProcessing->process_waveform(waveforms);
  int n_channels = processed_waveforms.size();
  for (int i = 0; i < n_channels; i++)
  {
    // this is for copying the truth info to the downstream object
    TowerInfo *towerwaveform = m_CalowaveformContainer->get_tower_at_channel(i);
    TowerInfo *towerinfo = m_CaloInfoContainer->get_tower_at_channel(i);
    towerinfo->copy_tower(towerwaveform);
    towerinfo->set_time(processed_waveforms.at(i).at(1));
    towerinfo->set_energy(processed_waveforms.at(i).at(0));
    towerinfo->set_time(processed_waveforms.at(i).at(1));
    towerinfo->set_pedestal(processed_waveforms.at(i).at(2));
    towerinfo->set_chi2(processed_waveforms.at(i).at(3));
    bool SZS = isSZS(processed_waveforms.at(i).at(1), processed_waveforms.at(i).at(3));
    if (processed_waveforms.at(i).at(4) == 0)
    {
      towerinfo->set_isRecovered(false);
    }
    else
    {
      towerinfo->set_isRecovered(true);
    }
    towerinfo->set_FitStatus(static_cast<bool>(processed_waveforms.at(i).at(5)));
    // ZDC pile-up flag (set_pileup_check) in the isBadChi2 bit, as in process_event
    if (m_dettype == CaloTowerDefs::ZDC && m_pileup_minheight > 0)
    {
      towerinfo->set_isBadChi2(processed_waveforms.at(i).size() > 6 && processed_waveforms.at(i).at(6) > 0);
    }
    int n_samples = waveforms.at(i).size();
    if (n_samples == m_nzerosuppsamples || SZS)
    {
      towerinfo->set_isZS(true);
    }
    for (int j = 0; j < n_samples; j++)
    {
      towerinfo->set_waveform_value(j, waveforms.at(i).at(j));
      if (std::round(waveforms.at(i).at(j)) >= m_saturation)
      {
        towerinfo->set_isSaturated(true);
      }
    }
  }
  waveforms.clear();

  return Fun4AllReturnCodes::EVENT_OK;
}

int CaloTowerBuilder::process_data(PHCompositeNode *topNode, std::vector<std::vector<float>> &waveforms)
{
  // this lambda function call is used for Event Packet and CaloPacket.
  // since we kept the method calls identical we can handle both of them in a single function
  auto process_packet = [&](auto *packet, int pid)
  {
    if (packet)
    {
      int nchannels = packet->iValue(0, "CHANNELS");
      unsigned int adc_skip_mask = 0;

      if (nchannels == 0)  // push back -1 and return for empty packets
      {
        for (int channel = 0; channel < m_nchannels; channel++)
        {
          if (skipChannel(channel, pid))
          {
            continue;
          }
          std::vector<float> waveform;
          waveform.reserve(m_nzerosuppsamples);
          for (int samp = 0; samp < m_nzerosuppsamples; samp++)
          {
            waveform.push_back(-1);
          }
          waveforms.push_back(waveform);
        }
        return Fun4AllReturnCodes::EVENT_OK;
      }

      if (m_dettype == CaloTowerDefs::CEMC)
      {
        adc_skip_mask = cdbttree->GetIntValue(pid, m_fieldname);
      }
      if (m_dettype == CaloTowerDefs::ZDC)
      {
        nchannels = m_nchannels;
      }
      if (nchannels > m_nchannels)  // packet is corrupted and reports too many channels
      {
        return Fun4AllReturnCodes::ABORTEVENT;
      }

      int n_pad_skip_mask = 0;
      for (int channel = 0; channel < nchannels; channel++)
      {
        if (skipChannel(channel, pid))
        {
          continue;
        }
        if (m_dettype == CaloTowerDefs::CEMC)
        {
          if (channel % 64 == 0)
          {
            unsigned int adcboard = (unsigned int) channel / 64;
            if ((adc_skip_mask >> adcboard) & 0x1U)
            {
              for (int iskip = 0; iskip < 64; iskip++)
              {
                n_pad_skip_mask++;
                std::vector<float> waveform;
                waveform.reserve(m_nzerosuppsamples);

                for (int samp = 0; samp < m_nzerosuppsamples; samp++)
                {
                  waveform.push_back(0);
                }
                waveforms.push_back(waveform);
                waveform.clear();
              }
            }
          }
        }

        std::vector<float> waveform;
        if (packet->iValue(channel, "SUPPRESSED"))
        {
	  waveform.reserve(m_nzerosuppsamples);
          waveform.push_back(packet->iValue(channel, "PRE"));
          waveform.push_back(packet->iValue(channel, "POST"));
        }
        else
        {
	  int nsamples = packet->iValue(channel, "SAMPLES");
	  waveform.reserve(nsamples);
          for (int samp = 0; samp < nsamples; samp++)
          {
            waveform.push_back(packet->iValue(samp, channel));
          }
        }
        waveforms.push_back(waveform);
        waveform.clear();
      }

      int nch_padded = nchannels;
      if (m_dettype == CaloTowerDefs::CEMC)
      {
        nch_padded += n_pad_skip_mask;
      }
      if (nch_padded < m_nchannels)
      {
        for (int channel = 0; channel < m_nchannels - nch_padded; channel++)
        {
          if (skipChannel(channel, pid))
          {
            continue;
          }
          std::vector<float> waveform;
          waveform.reserve(m_nzerosuppsamples);

          for (int samp = 0; samp < m_nzerosuppsamples; samp++)
          {
            waveform.push_back(0);
          }
          waveforms.push_back(waveform);
          waveform.clear();
        }
      }
    }
    else  // if the packet is missing treat constitutent channels as zero suppressed
    {
      for (int channel = 0; channel < m_nchannels; channel++)
      {
        if (skipChannel(channel, pid))
        {
          continue;
        }
        std::vector<float> waveform;
        waveform.reserve(2);
        for (int samp = 0; samp < m_nzerosuppsamples; samp++)
        {
          waveform.push_back(-1);  // push back -1 for missing packets
        }
        waveforms.push_back(waveform);
        waveform.clear();
      }
    }
    return Fun4AllReturnCodes::EVENT_OK;
  };

  Event *event = findNode::getClass<Event>(topNode, "PRDF");
  if (event)
  {
    if (event->getEvtType() != DATAEVENT)
    {
      return Fun4AllReturnCodes::ABORTEVENT;
    }
  }
  for (int pid = m_packet_low; pid <= m_packet_high; pid++)
  {
    if (event)
    {
      Packet *packet = event->getPacket(pid);
      if (process_packet(packet, pid) == Fun4AllReturnCodes::ABORTEVENT)
      {
        delete packet;
        return Fun4AllReturnCodes::ABORTEVENT;
      }
      delete packet;
    }
    else
    {
      CaloPacket *calopacket = findNode::getClass<CaloPacket>(topNode, pid);
      process_packet(calopacket, pid);
    }
  }

  return Fun4AllReturnCodes::EVENT_OK;
}
//____________________________________________________________________________..
int CaloTowerBuilder::process_event(PHCompositeNode *topNode)
{
  if (!m_isdata)
  {
    return process_sim();
  }
  std::vector<std::vector<float>> waveforms;
  if (process_data(topNode, waveforms) == Fun4AllReturnCodes::ABORTEVENT)
  {
    return Fun4AllReturnCodes::ABORTEVENT;
  }
  if (waveforms.empty())
  {
    return Fun4AllReturnCodes::EVENT_OK;
  }
  // waveform vector is filled here, now fill our output. methods from the base class make sure
  // we only fill what the chosen container version supports
  std::vector<std::vector<float>> processed_waveforms = WaveformProcessing->process_waveform(waveforms);

  int n_channels = processed_waveforms.size();
  for (int i = 0; i < n_channels; i++)
  {
    int idx = i;
    // Align sEPD ADC channels to TowerInfoContainer
    if (m_dettype == CaloTowerDefs::SEPD)
    {
      idx = cdbttree_sepd_map->GetIntValue(i, m_fieldname);
    }
    // IHCal cabling swaps: read tower i from the channel that actually sees it
    else if (m_dettype == CaloTowerDefs::HCALIN && m_doihcalswap)
    {
      const auto swapped = m_ihcal_swap_map.find(i);
      if (swapped != m_ihcal_swap_map.end())
      {
        idx = swapped->second;
      }
    }
    TowerInfo *towerinfo = m_CaloInfoContainer->get_tower_at_channel(i);
    towerinfo->set_time(processed_waveforms.at(idx).at(1));
    towerinfo->set_energy(processed_waveforms.at(idx).at(0));
    towerinfo->set_time(processed_waveforms.at(idx).at(1));
    towerinfo->set_pedestal(processed_waveforms.at(idx).at(2));
    towerinfo->set_chi2(processed_waveforms.at(idx).at(3));
    bool SZS = isSZS(processed_waveforms.at(idx).at(1), processed_waveforms.at(idx).at(3));

    if (processed_waveforms.at(idx).at(4) == 0)
    {
      towerinfo->set_isRecovered(false);
    }
    else
    {
      towerinfo->set_isRecovered(true);
    }
    towerinfo->set_FitStatus(static_cast<bool>(processed_waveforms.at(idx).at(5)));
    // ZDC pile-up flag (set_pileup_check) in the isBadChi2 bit
    if (m_dettype == CaloTowerDefs::ZDC && m_pileup_minheight > 0)
    {
      towerinfo->set_isBadChi2(processed_waveforms.at(idx).size() > 6 && processed_waveforms.at(idx).at(6) > 0);
    }
    int n_samples = waveforms.at(idx).size();
    towerinfo->set_nsample(n_samples);
    if (n_samples == m_nzerosuppsamples || SZS)
    {
      if (waveforms.at(idx).at(0) == -1)
      {
        towerinfo->set_isNotInstr(true);
      }
      else
      {
        towerinfo->set_isZS(true);
      }
    }

    for (int j = 0; j < n_samples; j++)
    {
      if (std::round(waveforms.at(idx).at(j)) >= m_saturation)
      {
        towerinfo->set_isSaturated(true);
      }
      towerinfo->set_waveform_value(j, waveforms.at(idx).at(j));
    }
  }
  waveforms.clear();

  return Fun4AllReturnCodes::EVENT_OK;
}

bool CaloTowerBuilder::skipChannel(int ich, int pid)
{
  if (m_dettype == CaloTowerDefs::SEPD)
  {
    int sector = ((ich + 1) / 32);
    int emptych = -999;
    // Run 24 cabling: ch 1 of packet 9001 is the empty one; Run 25 on: ch 14 as everywhere else
    if ((sector == 0) && (pid == 9001) && (m_runnumber < m_sepd_first_run25))
    {
      emptych = 1;
    }
    else
    {
      emptych = 14 + 32 * sector;
    }
    if (ich == emptych)
    {
      return true;
    }
  }

  if (m_dettype == CaloTowerDefs::ZDC)
  {
    if (((ich > 17) && (ich < 48)) || ((ich > 63) && (ich < 80)) || ((ich > 81) && (ich < 112)))
    {
      return true;
    }
  }

  return false;
}

bool CaloTowerBuilder::isSZS(float time, float chi2)
{
  // isfinite
  if (!std::isfinite(time) && !std::isfinite(chi2))
  {
    return true;
  }
  return false;
}

void CaloTowerBuilder::CreateNodeTree(PHCompositeNode *topNode)
{
  PHNodeIterator topNodeItr(topNode);
  // DST node
  PHCompositeNode *dstNode = dynamic_cast<PHCompositeNode *>(topNodeItr.findFirst("PHCompositeNode", "DST"));
  if (!dstNode)
  {
    std::cout << "PHComposite node created: DST" << std::endl;
    dstNode = new PHCompositeNode("DST");
    topNode->addNode(dstNode);
  }
  if (!m_isdata)
  {
    std::string waveformNodeName = m_inputNodePrefix + m_detector;
    m_CalowaveformContainer = findNode::getClass<TowerInfoContainer>(topNode, waveformNodeName);
    if (!m_CalowaveformContainer)
    {
      std::cout << PHWHERE << "simulation waveform container " << waveformNodeName << " not found" << std::endl;
      gSystem->Exit(1);
      exit(1);
    }
  }

  // towers
  PHNodeIterator nodeItr(dstNode);
  PHCompositeNode *DetNode;
  // enum CaloTowerDefs::DetectorSystem and TowerInfoContainer::DETECTOR are different!!!!
  TowerInfoContainer::DETECTOR DetectorEnum = TowerInfoContainer::DETECTOR::DETECTOR_INVALID;
  std::string DetectorNodeName;
  if (m_dettype == CaloTowerDefs::CEMC)
  {
    DetectorEnum = TowerInfoContainer::DETECTOR::EMCAL;
    DetectorNodeName = "CEMC";
  }
  else if (m_dettype == CaloTowerDefs::SEPD)
  {
    DetectorEnum = TowerInfoContainer::DETECTOR::SEPD;
    DetectorNodeName = "SEPD";
  }
  else if (m_dettype == CaloTowerDefs::ZDC)
  {
    DetectorEnum = TowerInfoContainer::DETECTOR::ZDC;
    DetectorNodeName = "ZDC";
  }
  else if (m_dettype == CaloTowerDefs::HCALIN)
  {
    DetectorEnum = TowerInfoContainer::DETECTOR::HCAL;
    DetectorNodeName = "HCALIN";
  }
  else if (m_dettype == CaloTowerDefs::HCALOUT)
  {
    DetectorEnum = TowerInfoContainer::DETECTOR::HCAL;
    DetectorNodeName = "HCALOUT";
  }
  else
  {
    std::cout << PHWHERE << " Invalid detector type " << m_dettype << std::endl;
    gSystem->Exit(1);
    exit(1);
  }
  DetNode = dynamic_cast<PHCompositeNode *>(nodeItr.findFirst("PHCompositeNode", DetectorNodeName));
  if (!DetNode)
  {
    DetNode = new PHCompositeNode(DetectorNodeName);
    dstNode->addNode(DetNode);
  }
  if (m_buildertype == CaloTowerDefs::kPRDFTowerv1)
  {
    m_CaloInfoContainer = new TowerInfoContainerv1(DetectorEnum);
  }
  else if (m_buildertype == CaloTowerDefs::kPRDFWaveform)
  {
    m_CaloInfoContainer = new TowerInfoContainerv5(DetectorEnum);
  }
  else if (m_buildertype == CaloTowerDefs::kWaveformTowerv2)
  {
    m_CaloInfoContainer = new TowerInfoContainerv2(DetectorEnum);
  }
  else if (m_buildertype == CaloTowerDefs::kPRDFTowerv4)
  {
    m_CaloInfoContainer = new TowerInfoContainerv4(DetectorEnum);
  }
  else if (m_buildertype == CaloTowerDefs::kWaveformTowerSimv1)
  {
    m_CaloInfoContainer = new TowerInfoContainerSimv1(DetectorEnum);
  }
  else
  {
    std::cout << PHWHERE << "invalid builder type " << m_buildertype << std::endl;
    gSystem->Exit(1);
    exit(1);
  }
  TowerNodeName = m_outputNodePrefix + m_detector;
  PHIODataNode<PHObject> *newTowerNode = new PHIODataNode<PHObject>(m_CaloInfoContainer, TowerNodeName, "PHObject");
  DetNode->addNode(newTowerNode);
}
