#include "SEpdMipValidator.h"

#include <epd/EPDDefs.h>

#include <calobase/TowerInfo.h>
#include <calobase/TowerInfoContainer.h>
#include <calobase/TowerInfoDefs.h>

#include <cdbobjects/CDBTTree.h>

#include <centrality/CentralityInfo.h>

#include <ffarawobjects/Gl1Packet.h>

#include <fun4all/Fun4AllReturnCodes.h>

#include <phool/PHCompositeNode.h>
#include <phool/getClass.h>
#include <phool/phool.h>

#include <TFile.h>
#include <TH1F.h>
#include <TH2F.h>
#include <TCanvas.h>
#include <TLine.h>

#include <iostream>
#include <cmath>

SEpdMipValidator::SEpdMipValidator(const std::string &name)
  : SubsysReco(name)
{
  // Initialize calibration constants to 1.0 (no calibration)
  for (int i = 0; i < m_nChannels; i++)
  {
    m_calibConstants[i] = 1.0;
  }
}

SEpdMipValidator::~SEpdMipValidator()
{
  if (m_outputFile)
  {
    delete m_outputFile;
  }
}

int SEpdMipValidator::Init(PHCompositeNode * /*topNode*/)
{
  std::cout << "SEpdMipValidator::Init - Creating validation histograms" << std::endl;

  if (!LoadCalibration())
  {
    std::cout << PHWHERE << "WARNING: Could not load calibration file, using default constants" << std::endl;
  }

  m_outputFile = new TFile(m_outputFileName.c_str(), "RECREATE");
  if (!m_outputFile || m_outputFile->IsZombie())
  {
    std::cout << PHWHERE << "ERROR: Cannot create output file " << m_outputFileName << std::endl;
    return Fun4AllReturnCodes::ABORTRUN;
  }

  // Binning set to match native ADC resolution (1 ADC/bin) to preserve full detector resolution
  h_raw_aggregate = new TH1F("h_raw_aggregate", "Raw ADC Spectrum (Before Calibration)",
                             5000, 0, 5000);
  h_raw_aggregate->GetXaxis()->SetTitle("Raw ADC");
  h_raw_aggregate->GetYaxis()->SetTitle("Counts");

  h_raw_map = new TH2F("h_raw_map", "Mean Raw ADC vs Channel",
                       24, 0, 24, 31, 0, 31);
  h_raw_map->GetXaxis()->SetTitle("Sector (0-11 South, 12-23 North)");
  h_raw_map->GetYaxis()->SetTitle("Tile");
  h_raw_map->GetZaxis()->SetTitle("Mean Raw ADC");

  // Increased binning from 500 to 2000 bins (0.005 N_MIP per bin)
  // to eliminate aliasing artifacts from ADC quantization
  h_calib_aggregate = new TH1F("h_calib_aggregate", "Calibrated Spectrum (After Calibration)",
                               2000, 0, 10);
  h_calib_aggregate->GetXaxis()->SetTitle("Calibrated Energy (N_{MIP})");
  h_calib_aggregate->GetYaxis()->SetTitle("Counts");

  h_calib_map = new TH2F("h_calib_map", "Mean Calibrated Energy vs Channel",
                         24, 0, 24, 31, 0, 31);
  h_calib_map->GetXaxis()->SetTitle("Sector (0-11 South, 12-23 North)");
  h_calib_map->GetYaxis()->SetTitle("Tile");
  h_calib_map->GetZaxis()->SetTitle("Mean Calibrated Energy (N_{MIP})");

  h_calib_mean_per_channel = new TH1F("h_calib_mean_per_channel",
                                      "Mean Calibrated Energy per Channel",
                                      m_nChannels, 0, m_nChannels);
  h_calib_mean_per_channel->GetXaxis()->SetTitle("Channel");
  h_calib_mean_per_channel->GetYaxis()->SetTitle("Mean Calibrated Energy (N_{MIP})");

  h_calibration_factors = new TH2F("h_calibration_factors", "Calibration Factors (MPV values)",
                                   24, 0, 24, 31, 0, 31);
  h_calibration_factors->GetXaxis()->SetTitle("Sector (0-11 South, 12-23 North)");
  h_calibration_factors->GetYaxis()->SetTitle("Tile");
  h_calibration_factors->GetZaxis()->SetTitle("MPV (ADC)");

  h_residuals = new TH1F("h_residuals", "Residuals: (Mean - Target) / Target",
                         200, -1.0, 1.0);
  h_residuals->GetXaxis()->SetTitle("Residual");
  h_residuals->GetYaxis()->SetTitle("Channels");

  h_residuals_map = new TH2F("h_residuals_map", "Residuals vs Position",
                             24, 0, 24, 31, 0, 31);
  h_residuals_map->GetXaxis()->SetTitle("Sector (0-11 South, 12-23 North)");
  h_residuals_map->GetYaxis()->SetTitle("Tile");
  h_residuals_map->GetZaxis()->SetTitle("Residual");

  h_channel_uniformity = new TH1F("h_channel_uniformity", "Channel Uniformity (RMS/Mean)",
                                  m_nChannels, 0, m_nChannels);
  h_channel_uniformity->GetXaxis()->SetTitle("Channel");
  h_channel_uniformity->GetYaxis()->SetTitle("RMS / Mean");

  // Increased resolution for better diagnostic capability
  h_before_vs_after = new TH2F("h_before_vs_after", "Raw ADC vs Calibrated Energy",
                               500, 0, 5000, 500, 0, 10);
  h_before_vs_after->GetXaxis()->SetTitle("Raw ADC");
  h_before_vs_after->GetYaxis()->SetTitle("Calibrated Energy (N_{MIP})");

  h_outlier_channels = new TH1F("h_outlier_channels", "Outlier Channels",
                                m_nChannels, 0, m_nChannels);
  h_outlier_channels->GetXaxis()->SetTitle("Channel");
  h_outlier_channels->GetYaxis()->SetTitle("Outlier Flag");

  for (int ich = 0; ich < m_nChannels; ich++)
  {
    unsigned int vkey = TowerInfoDefs::encode_epd(ich);
    int arm = TowerInfoDefs::get_epd_arm(vkey);
    int sector = TowerInfoDefs::get_epd_sector(vkey);
    int tile = vkey & 0x1F;
    int sector_map = sector + (arm == 1 ? 12 : 0);

    h_calibration_factors->SetBinContent(sector_map + 1, tile + 1, m_calibConstants[ich]);

    // Create per-tile histogram for ring validation plots
    h_nmip_by_tile[ich] = new TH1F(Form("h_nmip_tile_arm%d_sec%d_tile%d", arm, sector, tile),
                                   Form("Calibrated nMIP %s Sector %d Tile %d", arm == 0 ? "South" : "North", sector, tile),
                                   250, 0, 5);  // 0-5 nMIP, 0.02 nMIP/bin
    h_nmip_by_tile[ich]->GetXaxis()->SetTitle("Calibrated Energy (N_{MIP})");
    h_nmip_by_tile[ich]->GetYaxis()->SetTitle("Counts");
  }

  return Fun4AllReturnCodes::EVENT_OK;
}

int SEpdMipValidator::InitRun(PHCompositeNode *topNode)
{
  std::cout << "SEpdMipValidator::InitRun - Getting node pointers" << std::endl;

  m_towerContainer = findNode::getClass<TowerInfoContainer>(topNode, "TOWERS_SEPD");
  if (!m_towerContainer)
  {
    std::cout << PHWHERE << "ERROR: Cannot find TOWERS_SEPD node" << std::endl;
    return Fun4AllReturnCodes::ABORTEVENT;
  }

  return Fun4AllReturnCodes::EVENT_OK;
}

int SEpdMipValidator::process_event(PHCompositeNode *topNode)
{
  m_eventCounter++;

  // Apply trigger selection if required
  if (m_requireTrigger)
  {
    // Try packet number 14001 first (sPHENIX packet-number workaround)
    Gl1Packet *gl1packet = findNode::getClass<Gl1Packet>(topNode, 14001);
    if (!gl1packet)
    {
      // Fallback to standard name
      gl1packet = findNode::getClass<Gl1Packet>(topNode, "GL1Packet");
    }

    if (!gl1packet)
    {
      m_skippedEvents++;
      return Fun4AllReturnCodes::EVENT_OK;
    }

    uint64_t triggerVector = gl1packet->getScaledVector();
    bool triggerPassed = (triggerVector & m_triggerMask) != 0;

    if (!triggerPassed)
    {
      m_skippedEvents++;
      return Fun4AllReturnCodes::EVENT_OK;
    }

    m_triggeredEvents++;
  }

  // Apply centrality cut if required
  if (m_requireCentrality)
  {
    CentralityInfo *cent_node = findNode::getClass<CentralityInfo>(topNode, "CentralityInfo");
    if (!cent_node)
    {
      m_centralityFailedEvents++;
      return Fun4AllReturnCodes::EVENT_OK;
    }

    if (!cent_node->has_centile(CentralityInfo::PROP::mbd_NS))
    {
      m_centralityFailedEvents++;
      return Fun4AllReturnCodes::EVENT_OK;
    }

    float centrality = cent_node->get_centile(CentralityInfo::PROP::mbd_NS);
    if (centrality < m_centralityMin || centrality > m_centralityMax)
    {
      m_centralityFailedEvents++;
      return Fun4AllReturnCodes::EVENT_OK;
    }

    m_centralityPassedEvents++;
  }

  unsigned int ntowers = m_towerContainer->size();
  for (unsigned int ich = 0; ich < ntowers && ich < m_nChannels; ich++)
  {
    TowerInfo *tower = m_towerContainer->get_tower_at_channel(ich);
    if (!tower)
    {
      continue;
    }

    float raw_adc = tower->get_energy();
    if (raw_adc <= 0) continue;

    if (m_calibConstants[ich] == 1.0) continue;

    float calib_energy = ApplyCalibration(ich, raw_adc);

    h_raw_aggregate->Fill(raw_adc);
    h_calib_aggregate->Fill(calib_energy);
    h_before_vs_after->Fill(raw_adc, calib_energy);

    // Fill per-tile histogram for ring validation
    h_nmip_by_tile[ich]->Fill(calib_energy);

    // Fill per-channel mean histograms (will compute mean in End())
    h_calib_mean_per_channel->Fill(ich, calib_energy);
  }

  return Fun4AllReturnCodes::EVENT_OK;
}

int SEpdMipValidator::End(PHCompositeNode * /*topNode*/)
{
  std::cout << "SEpdMipValidator::End - Computing validation statistics" << std::endl;
  std::cout << "Processed " << m_eventCounter << " events" << std::endl;

  for (int ich = 0; ich < m_nChannels; ich++)
  {
    unsigned int vkey = TowerInfoDefs::encode_epd(ich);
    int arm = TowerInfoDefs::get_epd_arm(vkey);
    int sector = TowerInfoDefs::get_epd_sector(vkey);
    int tile = vkey & 0x1F;
    int sector_map = sector + (arm == 1 ? 12 : 0);

    double mean_calib = h_calib_mean_per_channel->GetBinContent(ich + 1) / m_eventCounter;

    h_calib_map->SetBinContent(sector_map + 1, tile + 1, mean_calib);

    double residual = (mean_calib - m_targetMipPeak) / m_targetMipPeak;
    h_residuals->Fill(residual);
    h_residuals_map->SetBinContent(sector_map + 1, tile + 1, residual);

    if (std::abs(residual) > m_validationTolerance)
    {
      h_outlier_channels->SetBinContent(ich + 1, 1.0);
      m_nOutliers++;
      std::cout << "WARNING: Channel " << ich << " (side=" << (arm == 0 ? "South" : "North") << ", sec=" << sector
                << ", tile=" << tile << ") is an outlier: residual = " << residual << std::endl;
    }
  }

  // Generate ring validation overlay plots
  std::cout << "SEpdMipValidator::End - Generating ring validation plots" << std::endl;

  // Color palette for overlaying multiple histograms
  const int nColors = 24;
  const int colors[24] = {
    kRed, kBlue, kGreen+2, kMagenta, kCyan, kOrange, kViolet, kSpring,
    kRed+2, kBlue+2, kGreen, kMagenta+2, kCyan+2, kOrange+2, kViolet+2, kSpring+2,
    kRed-7, kBlue-7, kGreen-7, kMagenta-7, kCyan-7, kOrange-7, kViolet-7, kSpring-7
  };

  for (int arm = 0; arm < 2; arm++)
  {
    for (int ring = 0; ring < 16; ring++)
    {
      TCanvas *c = new TCanvas(Form("c_ring%d_arm%d", ring, arm),
                               Form("Ring %d %s Validation", ring, arm == 0 ? "South" : "North"),
                               1000, 700);
      c->cd();
      c->SetLogy();  // Use logarithmic y-axis for better visibility of full dynamic range

      int color_index = 0;
      double max_y = 0;

      // First pass: find all histograms for this ring/arm and determine max Y
      for (int ich = 0; ich < m_nChannels; ich++)
      {
        unsigned int rkey = TowerInfoDefs::encode_epd(ich);
        int ch_arm = TowerInfoDefs::get_epd_arm(rkey);
        int tile_id = rkey & 0x1F;
        int ch_ring = GetRingFromTile(tile_id);

        if (ch_arm == arm && ch_ring == ring && h_nmip_by_tile[ich]->GetEntries() > 0)
        {
          double hist_max = h_nmip_by_tile[ich]->GetMaximum();
          if (hist_max > max_y) max_y = hist_max;
        }
      }

      // Second pass: draw histograms
      bool first = true;
      for (int ich = 0; ich < m_nChannels; ich++)
      {
        unsigned int rkey = TowerInfoDefs::encode_epd(ich);
        int ch_arm = TowerInfoDefs::get_epd_arm(rkey);
        int tile_id = rkey & 0x1F;
        int ch_ring = GetRingFromTile(tile_id);

        if (ch_arm == arm && ch_ring == ring && h_nmip_by_tile[ich]->GetEntries() > 0)
        {
          h_nmip_by_tile[ich]->SetLineColor(colors[color_index % nColors]);
          h_nmip_by_tile[ich]->SetLineWidth(2);
          h_nmip_by_tile[ich]->SetStats(0);

          if (first)
          {
            h_nmip_by_tile[ich]->SetMaximum(max_y * 1.1);
            h_nmip_by_tile[ich]->SetTitle(Form("Ring %d %s - MIP Calibration Validation;Calibrated Energy (N_{MIP});Counts",
                                               ring, arm == 0 ? "South" : "North"));
            h_nmip_by_tile[ich]->Draw("HIST");
            first = false;
          }
          else
          {
            h_nmip_by_tile[ich]->Draw("HIST SAME");
          }
          color_index++;
        }
      }

      // Add vertical line at target MIP peak (should be at 1.0)
      TLine *targetLine = new TLine(m_targetMipPeak, 0, m_targetMipPeak, max_y * 1.1);
      targetLine->SetLineColor(kBlack);
      targetLine->SetLineWidth(3);
      targetLine->SetLineStyle(2);
      targetLine->Draw();

      c->Update();
      c->SaveAs(Form("ring_validation_arm%d_ring%d.png", arm, ring));
      delete c;
    }
  }

  std::cout << "Generated 32 ring validation plots (16 rings × 2 arms)" << std::endl;

  std::cout << "Validation Summary:" << std::endl;
  std::cout << "  Target MIP peak: " << m_targetMipPeak << std::endl;
  std::cout << "  Tolerance: ±" << (m_validationTolerance * 100) << "%" << std::endl;
  std::cout << "  Number of outlier channels: " << m_nOutliers << " / " << m_nChannels << std::endl;

  if (m_requireCentrality)
  {
    std::cout << "Centrality statistics:" << std::endl;
    std::cout << "  Range: " << (m_centralityMin * 100) << "-" << (m_centralityMax * 100) << "%" << std::endl;
    std::cout << "  Passed events: " << m_centralityPassedEvents << std::endl;
    std::cout << "  Failed events: " << m_centralityFailedEvents << std::endl;
  }

  if (m_requireTrigger)
  {
    std::cout << "Trigger statistics:" << std::endl;
    std::cout << "  Trigger bit: " << m_triggerBit << std::endl;
    std::cout << "  Triggered events: " << m_triggeredEvents << std::endl;
    std::cout << "  Skipped (no trigger): " << m_skippedEvents << std::endl;
  }

  if (m_outputFile)
  {
    m_outputFile->cd();

    if (h_raw_aggregate) h_raw_aggregate->Write();
    if (h_raw_map) h_raw_map->Write();
    if (h_calib_aggregate) h_calib_aggregate->Write();
    if (h_calib_map) h_calib_map->Write();
    if (h_calib_mean_per_channel) h_calib_mean_per_channel->Write();
    if (h_calibration_factors) h_calibration_factors->Write();
    if (h_residuals) h_residuals->Write();
    if (h_residuals_map) h_residuals_map->Write();
    if (h_channel_uniformity) h_channel_uniformity->Write();
    if (h_before_vs_after) h_before_vs_after->Write();
    if (h_outlier_channels) h_outlier_channels->Write();

    m_outputFile->Close();

    std::cout << "Validation results written to " << m_outputFileName << std::endl;
  }

  return Fun4AllReturnCodes::EVENT_OK;
}

bool SEpdMipValidator::LoadCalibration()
{
  std::cout << "SEpdMipValidator::LoadCalibration - Loading from " << m_calibFileName << std::endl;

  CDBTTree *cdbttree = new CDBTTree(m_calibFileName);

  for (int ich = 0; ich < m_nChannels; ich++)
  {
    float calib = cdbttree->GetFloatValue(ich, "sepd_calib");
    if (calib > 0)
    {
      m_calibConstants[ich] = calib;
    }
    else
    {
      std::cout << "WARNING: Invalid calibration for channel " << ich << ", using default 1.0" << std::endl;
      m_calibConstants[ich] = 1.0;
    }
  }

  delete cdbttree;

  m_calibLoaded = true;
  std::cout << "Calibration loaded successfully" << std::endl;

  return true;
}

float SEpdMipValidator::ApplyCalibration(int channel, float raw_adc)
{
  if (channel < 0 || channel >= m_nChannels)
  {
    return 0.0;
  }

  // Calibrated energy = raw ADC / MPV
  return raw_adc / m_calibConstants[channel];
}

int SEpdMipValidator::GetRingFromTile(int tile_id) const
{
  // Mapping from tile (channel within sector) to ring (rbin)
  // Based on TowerInfoDefs.cc epd_rmap array
  static const int epd_rmap[31] = {
    0, 1, 1, 2, 2, 3, 3, 4, 4, 5, 5, 6, 6, 7, 7,
    8, 8, 9, 9, 10, 10, 11, 11, 12, 12, 13, 13, 14, 14, 15, 15
  };

  if (tile_id >= 0 && tile_id < 31)
  {
    return epd_rmap[tile_id];
  }
  return -1;  // Invalid tile ID
}

void SEpdMipValidator::SetTriggerSelection(int triggerBit)
{
  if (triggerBit >= 0 && triggerBit < 64)
  {
    m_requireTrigger = true;
    m_triggerBit = triggerBit;
    m_triggerMask = 1ULL << triggerBit;
    std::cout << "SEpdMipValidator: Trigger selection enabled for bit " << triggerBit << std::endl;
  }
  else
  {
    m_requireTrigger = false;
    std::cout << "SEpdMipValidator: Trigger selection disabled" << std::endl;
  }
}

void SEpdMipValidator::SetCentralityRange(float min, float max)
{
  m_centralityMin = min;
  m_centralityMax = max;
  std::cout << "SEpdMipValidator: Centrality range set to " << (min * 100) << "-" << (max * 100) << "%" << std::endl;
}

void SEpdMipValidator::SetRequireCentrality(bool require)
{
  m_requireCentrality = require;
  std::cout << "SEpdMipValidator: Centrality requirement " << (require ? "enabled" : "disabled") << std::endl;
}
