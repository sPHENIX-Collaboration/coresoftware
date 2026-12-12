#include "StreamingLumiReco.h"

#include "BcoInfo.h"
#include "StreamingBcoInfo.h"
#include "StreamingLumiInfo.h"
#include "StreamingLumiInfov1.h"

#include <ffaobjects/SyncDefs.h>
#include <ffaobjects/SyncObject.h>

#include <ffarawobjects/Gl1Packet.h>

#include <fun4all/Fun4AllReturnCodes.h>
#include <fun4all/SubsysReco.h>  // for SubsysReco
#include <fun4all/Fun4AllHistoManager.h>
#include <fun4all/Fun4AllServer.h>


#include <phool/PHCompositeNode.h>
#include <phool/PHNode.h>          // for PHNode
#include <phool/PHNodeIterator.h>  // for PHNodeIterator
#include <phool/getClass.h>
#include <phool/phool.h>  // for PHWHERE
#include <phool/sphenix_constants.h> // for MDB_NS_xsec

#include <TH1.h>

#include <iostream>

StreamingLumiReco::StreamingLumiReco(const std::string &name)
  : SubsysReco(name)
{
  return;
}

int StreamingLumiReco::Init(PHCompositeNode *topNode)
{
  int iret = CreateNodeTree(topNode);
  return iret;
}

int StreamingLumiReco::InitRun(PHCompositeNode * topNode)
{
  PHNodeIterator iter(topNode);
  PHCompositeNode *runNode;
  runNode = dynamic_cast<PHCompositeNode *>(iter.findFirst("PHCompositeNode", "RUN"));
  if (!runNode)
  {
    std::cout << PHWHERE << " Run Node is missing doing nothing" << std::endl;
    return Fun4AllReturnCodes::ABORTRUN;
  }

  m_streaming_lumi_info = findNode::getClass<StreamingLumiInfo>(topNode, "STREAMINGLUMIINFO");
  if (!m_streaming_lumi_info)
  {
    m_streaming_lumi_info = new StreamingLumiInfov1();
    PHIODataNode<PHObject> *luminode = new PHIODataNode<PHObject>(m_streaming_lumi_info, "STREAMINGLUMIINFO", "PHObject");
    runNode->addNode(luminode);
  }
  return Fun4AllReturnCodes::EVENT_OK;
}

int StreamingLumiReco::CreateNodeTree(PHCompositeNode *topNode)
{
  PHNodeIterator iter(topNode);
  PHCompositeNode *dstNode;
  dstNode = dynamic_cast<PHCompositeNode *>(iter.findFirst("PHCompositeNode", "DST"));
  if (!dstNode)
  {
    std::cout << PHWHERE << " DST Node is missing doing nothing" << std::endl;
    return Fun4AllReturnCodes::ABORTRUN;
  }
  return Fun4AllReturnCodes::EVENT_OK;
}

int StreamingLumiReco::process_event(PHCompositeNode *topNode)
{
  StreamingBcoInfo *streaming_bcoinfo = findNode::getClass<StreamingBcoInfo>(topNode, "STREAMINGBCOINFO");
  BcoInfo *bcoinfo = findNode::getClass<BcoInfo>(topNode, "BCOINFO");

  if (bcoinfo)
  {
    int bunchno = bcoinfo->get_current_bunchno();
    if (bunchno < 0 || bunchno >= m_bunches)
    {
      if (Verbosity() > 0)
      {
        std::cout << PHWHERE << " invalid bunch number: " << bunchno << std::endl;
      }
      return Fun4AllReturnCodes::ABORTEVENT;
    }

    // Are these really MBDNS scalers? The name seems misleading

    m_bunchnumber_MBDNS[bunchno] = bcoinfo->get_current_MBDNS_scalers();
    m_bunchnumber_ZDCNS[bunchno] = bcoinfo->get_current_ZDCNS_scalers();


    m_rawgl1scaler = bcoinfo->get_current_rawgl1scalers();

    if ((Verbosity() > 10))
    {
      std::cout << " bunchno : " << bunchno << std::endl;
      std::cout << " rawgl1scalers :  " << m_rawgl1scaler << std::endl;
      std::cout << " MBDNS_scalers : " << bcoinfo->get_current_MBDNS_scalers() << std::endl;
      std::cout << " m_bunchnumber_MBDNS : " << m_bunchnumber_MBDNS[bunchno] << std::endl;
    }
  
    if (streaming_bcoinfo)
    {
      //if (gtm_bco != streaming_bcoinfo->get_bco()) { std::cout << "BCO MISMATCH!!! : gtm_bco : " << gtm_bco << " bco " << streaming_bcoinfo->get_bco() << std::endl;}

      // Double check Zhiwan's logic for assigning the adjusted bunch!
      int lower = streaming_bcoinfo->get_bco_streaming_window().first - streaming_bcoinfo->get_bco();
      int upper = streaming_bcoinfo->get_bco_streaming_window().second - streaming_bcoinfo->get_bco();
      for(int i = lower; i <= upper; i++)
      {
        int adjusted_bunch = bunchno + i;
        while (adjusted_bunch < 0)
        {
            adjusted_bunch += 120;
        }
        while (adjusted_bunch > 119)
        {
            adjusted_bunch -= 120;
        }
        // ABORT GAP!
        if (adjusted_bunch>110) { continue; }

        // Make sure this is the correct way to count crossings! Need to zero out for each run!
        if(i!=0 || streaming_bcoinfo->get_usable_bco_tag())
        {
          m_bunchnumber_crossings[adjusted_bunch] += 1;
        }
      }
    }
  }
  return Fun4AllReturnCodes::EVENT_OK;
}

int StreamingLumiReco::EndRun(int /*runnumber*/)
{
  uint64_t rawgl1scalers_per_bunch = m_rawgl1scaler/120.;

  // temporary until we save it in sphenix_constants...
  double xsec_ZDCNS = 0.2378*1e9;
  for (int i=0; i<m_bunches; i++)
  {

    m_bunchnumber_lumi[i] = ( m_bunchnumber_crossings[i] * m_bunchnumber_MBDNS[i] ) / ( rawgl1scalers_per_bunch * sphenix_constants::m_xsec_MBDNS );
    m_bunchnumber_lumi_ZDC[i] = ( m_bunchnumber_crossings[i] * m_bunchnumber_ZDCNS[i] ) / ( rawgl1scalers_per_bunch * xsec_ZDCNS );


    m_lumi += m_bunchnumber_lumi[i];
    m_lumi_ZDC += m_bunchnumber_lumi_ZDC[i];

    if (Verbosity() > 1)
    {
      std::cout << "bunchno : " << i << " m_bunchnumber_MBDNS  : " << m_bunchnumber_MBDNS[i] << std::endl;
      std::cout << "bunchno : " << i << " m_bunchnumber_crossings  : " << m_bunchnumber_crossings[i] << std::endl;
      std::cout << "bunchno : " << i << " lumi : " << m_bunchnumber_lumi[i] << std::endl;
      std::cout << std::endl;

      std::cout << "bunchno : " << i << " m_bunchnumber_ZDCNS  : " << m_bunchnumber_ZDCNS[i] << std::endl;
      std::cout << "bunchno : " << i << " lumi_ZDC : " << m_bunchnumber_lumi_ZDC[i] << std::endl;
      std::cout << std::endl;
      std::cout << std::endl;

    }
  }
  if (!m_streaming_lumi_info)
  {
    std::cout << PHWHERE << " STREAMINGLUMIINFO node missing in EndRun" << std::endl;
    return Fun4AllReturnCodes::ABORTRUN;
  }

  m_streaming_lumi_info->set_bunchnumber_lumi(get_bunchnumber_lumi());
  m_streaming_lumi_info->set_lumi(get_lumi());
  m_streaming_lumi_info->set_bunchnumber_lumi_ZDC(get_bunchnumber_lumi_ZDC());
  m_streaming_lumi_info->set_lumi_ZDC(get_lumi_ZDC());


  
  if (Verbosity() > 1)
  {
    std::cout << "MBD xsec : " << sphenix_constants::m_xsec_MBDNS << std::endl;
    std::cout << "ZDC xsec : " << xsec_ZDCNS << std::endl;
    std::cout << "total lumi : " << m_lumi << std::endl;
    std::cout << "total lumi (ZDC) : " << m_lumi_ZDC << std::endl;

  }

  m_bunchnumber_lumi.fill(0);
  m_bunchnumber_lumi_ZDC.fill(0);
  m_bunchnumber_crossings.fill(0);
  m_bunchnumber_MBDNS.fill(0);
  m_bunchnumber_ZDCNS.fill(0);
  m_lumi = 0.;
  m_lumi_ZDC = 0.;
  m_rawgl1scaler = 0;

  return Fun4AllReturnCodes::EVENT_OK;
}
