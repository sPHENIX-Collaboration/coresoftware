#ifndef SEPDMIPCALIB_SEPDFITPAGE_H
#define SEPDMIPCALIB_SEPDFITPAGE_H

#include "SEpdJointFit.h"
#include "SEpdLangauMode.h"
#include "SEpdRingModel.h"

#include <TCanvas.h>
#include <TColor.h>
#include <TGraph.h>
#include <TH1.h>
#include <TLatex.h>
#include <TLegend.h>
#include <TLine.h>
#include <TPad.h>
#include <TStyle.h>

#include <algorithm>
#include <cmath>
#include <memory>
#include <string>
#include <vector>

struct SEpdFitPage
{
  int channel = -1;
  std::string status;
  bool joint = false;
  int jointCode = -1;
  int maxMip = 1;
  double mpv = 0.0;
  double sigmaL = 0.0;
  double sigmaG = 0.0;
  double occupancy = 0.0;
  double signalAmplitude = 0.0;
  double backgroundAmplitude = 0.0;
  double slope = 0.0;
  double lo = 0.0;
  double hi = 0.0;
  double chi2ndf = -1.0;
  double peak = -1.0;
  double stage1Peak = -1.0;
  double direct = -1.0;
  double payload = -1.0;
  std::string payloadLabel;
};

inline std::string sepd_fit_page_histogram_name(int ich)
{
  const int rem = ich % 372;
  return "h_tile_arm" + std::to_string(ich / 372) + "_sec" + std::to_string(rem / 31) + "_tile" + std::to_string(rem % 31);
}

inline bool sepd_fit_page_has_fit(const SEpdFitPage &p)
{
  return p.mpv > 0.0 && p.sigmaL > 0.0 && p.hi > p.lo && p.signalAmplitude > 0.0;
}

inline double sepd_fit_page_term(const SEpdFitPage &p, double x, int n)
{
  if (!p.joint || p.maxMip <= 1)
  {
    return n == 1 ? p.signalAmplitude * sepd_langau_value(x, p.mpv, p.sigmaL, p.sigmaG, 100) : 0.0;
  }
  double w = 1.0;
  double norm = 0.0;
  double wn = 0.0;
  for (int m = 1; m <= p.maxMip; ++m)
  {
    w *= p.occupancy / m;
    norm += w;
    if (m == n)
    {
      wn = w;
    }
  }
  if (norm <= 0.0)
  {
    return 0.0;
  }
  const double rn = static_cast<double>(n);
  return p.signalAmplitude * wn / norm *
         sepd_langau_value(x, sepd_nmip_landau_location(p.mpv, p.sigmaL, n), rn * p.sigmaL, std::sqrt(rn) * p.sigmaG, 100);
}

inline double sepd_fit_page_background(const SEpdFitPage &p, double x)
{
  return p.joint ? p.backgroundAmplitude * std::exp(-p.slope * (x - p.lo)) : 0.0;
}

inline double sepd_fit_page_total(const SEpdFitPage &p, double x)
{
  double s = 0.0;
  if (p.joint && p.maxMip > 1)
  {
    s = p.signalAmplitude * sepd_multimip_value(x, p.mpv, p.sigmaL, p.sigmaG, p.occupancy, p.maxMip);
  }
  else
  {
    s = sepd_fit_page_term(p, x, 1);
  }
  return s + sepd_fit_page_background(p, x);
}

inline double sepd_fit_page_stage1_amplitude(const TH1 *hist, double mpv, double sigmaL, double sigmaG, double lo, double hi)
{
  if (!hist || !(hi > lo) || !(mpv > 0.0) || !(sigmaL > 0.0))
  {
    return 0.0;
  }
  const int b0 = hist->GetXaxis()->FindBin(lo);
  const int b1 = hist->GetXaxis()->FindBin(hi);
  double counts = 0.0;
  for (int b = b0; b <= b1; ++b)
  {
    counts += hist->GetBinContent(b);
  }
  const double xlo = hist->GetXaxis()->GetBinLowEdge(b0);
  const double xhi = hist->GetXaxis()->GetBinUpEdge(b1);
  const int nsteps = 400;
  const double dx = (xhi - xlo) / nsteps;
  double integral = 0.0;
  for (int i = 0; i <= nsteps; ++i)
  {
    const double wt = (i == 0 || i == nsteps) ? 0.5 : 1.0;
    integral += wt * sepd_langau_value(xlo + i * dx, mpv, sigmaL, sigmaG, 100);
  }
  integral *= dx;
  return integral > 0.0 ? counts / integral : 0.0;
}

inline TGraph *sepd_fit_page_curve(const SEpdFitPage &p, double binWidth, int npts = 400)
{
  TGraph *g = new TGraph();
  if (!sepd_fit_page_has_fit(p) || npts < 2)
  {
    return g;
  }
  for (int i = 0; i < npts; ++i)
  {
    const double x = p.lo + (p.hi - p.lo) * i / (npts - 1);
    g->SetPoint(i, x, binWidth * sepd_fit_page_total(p, x));
  }
  return g;
}

struct SEpdFitBook
{
  float paperX = 20.0F;
  float paperY = 26.0F;
};

inline SEpdFitBook sepd_open_fit_book(TCanvas *c, const std::string &path)
{
  SEpdFitBook book;
  gStyle->GetPaperSize(book.paperX, book.paperY);
  const double aspect = static_cast<double>(c->GetWw()) / std::max(1U, c->GetWh());
  gStyle->SetPaperSize(26.0F, static_cast<float>(26.0 / aspect));
  c->Print((path + "[").c_str());
  return book;
}

inline void sepd_close_fit_book(TCanvas *c, const std::string &path, const SEpdFitBook &book)
{
  c->Print((path + "]").c_str());
  gStyle->SetPaperSize(book.paperX, book.paperY);
}

inline void sepd_print_fit_page(TCanvas *c, const TH1 *hist, const SEpdFitPage &p, const std::string &target)
{
  std::vector<std::unique_ptr<TObject>> keep;
  auto own = [&keep](auto *o)
  {
    keep.emplace_back(o);
    return o;
  };

  const int termColor[4] = {kGreen + 2, kOrange + 7, kAzure + 1, kViolet + 1};
  const int colTotal = kBlue + 2;
  const int colStage1 = kRed + 1;
  const int colDirect = kGray + 2;
  const int colPeak = kGreen + 3;
  const int colPayload = kMagenta + 1;
  const int colBgFill = TColor::GetColor("#e3e3e3");

  const int side = p.channel / 372;
  const int sector = (p.channel % 372) / 31;
  const int tile = (p.channel % 372) % 31;
  const int ring = sepd_ring_of_channel(p.channel);
  const bool fitted = sepd_fit_page_has_fit(p);
  const bool multi = fitted && p.joint && p.maxMip > 1;
  const bool hasBg = fitted && p.joint && p.backgroundAmplitude > 0.0;
  const bool showStage1 = p.joint && p.stage1Peak > 0.0;
  const bool showPayload = p.payload > 0.0 && !(p.peak > 0.0 && std::fabs(p.payload / p.peak - 1.0) < 1e-3);

  c->cd();
  c->Clear();
  TPad *head = new TPad("sepd_fit_page_head", "", 0.0, 0.9, 1.0, 1.0);
  TPad *body = new TPad("sepd_fit_page_body", "", 0.0, 0.0, 1.0, 0.9);
  head->Draw();
  body->Draw();

  TGraph *legData = own(new TGraph());
  legData->SetMarkerStyle(20);
  legData->SetMarkerSize(0.8);
  legData->SetLineColor(kBlack);
  TGraph *legTotal = own(new TGraph());
  legTotal->SetLineColor(colTotal);
  legTotal->SetLineWidth(2);
  TGraph *legBg = own(new TGraph());
  legBg->SetFillColor(colBgFill);
  legBg->SetLineColor(kGray + 2);
  legBg->SetLineStyle(2);
  legBg->SetLineWidth(2);
  TLine *legPeak = own(new TLine());
  legPeak->SetLineColor(colPeak);
  legPeak->SetLineStyle(10);
  legPeak->SetLineWidth(3);
  TLine *legDir = own(new TLine());
  legDir->SetLineColor(colDirect);
  legDir->SetLineStyle(3);
  legDir->SetLineWidth(3);
  TLine *legS1 = own(new TLine());
  legS1->SetLineColor(colStage1);
  legS1->SetLineStyle(7);
  legS1->SetLineWidth(2);
  TLine *legPay = own(new TLine());
  legPay->SetLineColor(colPayload);
  legPay->SetLineStyle(1);
  legPay->SetLineWidth(2);

  head->cd();
  TLegend *leg = own(new TLegend(0.01, 0.04, 0.99, 0.96));
  leg->SetNColumns(5);
  leg->SetBorderSize(0);
  leg->SetFillStyle(0);
  leg->SetTextSize(0.22);
  leg->AddEntry(legData, "data", "pe");
  if (fitted)
  {
    leg->AddEntry(legTotal, p.joint ? "total fit" : "stage-1 fit", "l");
  }
  if (multi)
  {
    for (int n = 1; n <= p.maxMip; ++n)
    {
      TGraph *g = own(new TGraph());
      g->SetLineColor(termColor[(n - 1) % 4]);
      g->SetLineWidth(2);
      leg->AddEntry(g, Form("%d MIP", n), "l");
    }
  }
  if (hasBg)
  {
    leg->AddEntry(legBg, "exponential continuum", "lf");
  }
  if (p.peak > 0.0)
  {
    leg->AddEntry(legPeak, "1-MIP peak (fit)", "l");
  }
  if (p.direct > 0.0)
  {
    leg->AddEntry(legDir, "direct peak", "l");
  }
  if (showStage1)
  {
    leg->AddEntry(legS1, "stage-1 peak", "l");
  }
  if (showPayload)
  {
    leg->AddEntry(legPay, p.payloadLabel.empty() ? "payload" : p.payloadLabel.c_str(), "l");
  }
  leg->Draw();

  body->cd();
  body->SetLeftMargin(0.09);
  body->SetRightMargin(0.3);
  body->SetTopMargin(0.03);
  body->SetBottomMargin(0.11);
  body->SetLogy(true);

  TLatex tx;
  tx.SetNDC();
  tx.SetTextAlign(13);
  const double xt = 0.72;
  const std::string where = Form("%s, sector %d, tile %d", side == 0 ? "south" : "north", sector, tile);
  const std::string where2 = Form("ring %d, channel %d", ring, p.channel);

  if (!hist)
  {
    tx.SetTextFont(62);
    tx.SetTextSize(0.04);
    tx.DrawLatex(xt, 0.95, where.c_str());
    tx.DrawLatex(xt, 0.89, where2.c_str());
    tx.SetTextFont(42);
    tx.DrawLatex(xt, 0.81, "histogram not found");
    c->Print(target.c_str());
    c->Clear();
    return;
  }

  const double xlo = std::max(fitted ? 20.0 : -50.0, hist->GetXaxis()->GetXmin());
  const double xhi = std::min(fitted ? p.hi + 60.0 : 1000.0, hist->GetXaxis()->GetXmax());
  TH1 *h = own(static_cast<TH1 *>(hist->Clone("sepd_fit_page_hist")));
  h->SetDirectory(nullptr);
  const int rebin = std::max(1, static_cast<int>(std::lround((xhi - xlo) / 150.0 / h->GetBinWidth(1))));
  h->Rebin(rebin);
  const double bw = h->GetBinWidth(1);
  h->GetXaxis()->SetRangeUser(xlo, xhi);
  double ymax = 0.0;
  const double ylo = fitted ? p.lo : xlo;
  const double yhi = fitted ? p.hi : xhi;
  for (int b = h->FindBin(ylo); b <= h->FindBin(yhi); ++b)
  {
    ymax = std::max(ymax, h->GetBinContent(b));
  }
  if (!(ymax > 0.0))
  {
    ymax = std::max(1.0, h->GetMaximum());
  }
  h->SetMaximum(8.0 * ymax);
  h->SetMinimum(std::max(0.5, 2e-3 * ymax));
  h->SetStats(false);
  h->SetTitle(Form(";ADC;counts / %g ADC", bw));
  h->GetXaxis()->SetTitleSize(0.045);
  h->GetXaxis()->SetLabelSize(0.04);
  h->GetYaxis()->SetTitleSize(0.045);
  h->GetYaxis()->SetLabelSize(0.04);
  h->GetYaxis()->SetTitleOffset(1.05);
  h->SetMarkerStyle(20);
  h->SetMarkerSize(0.6);
  h->SetLineColor(kBlack);
  h->Draw("AXIS");
  const double ymin = h->GetMinimum();

  const int npts = 300;
  if (hasBg)
  {
    TGraph *shade = own(new TGraph());
    TGraph *bgLine = own(new TGraph());
    for (int i = 0; i < npts; ++i)
    {
      const double x = p.lo + (p.hi - p.lo) * i / (npts - 1);
      const double v = bw * sepd_fit_page_background(p, x);
      shade->SetPoint(i, x, std::max(v, ymin));
      bgLine->SetPoint(i, x, v);
    }
    shade->SetPoint(shade->GetN(), p.hi, ymin);
    shade->SetPoint(shade->GetN(), p.lo, ymin);
    shade->SetFillColor(colBgFill);
    shade->SetLineWidth(0);
    shade->Draw("F same");
    bgLine->SetLineColor(kGray + 2);
    bgLine->SetLineStyle(2);
    bgLine->SetLineWidth(2);
    bgLine->Draw("L same");
    TLatex *bgLab = own(new TLatex(p.lo + 0.02 * (p.hi - p.lo), ymin * 1.6, "#splitline{exponential}{continuum}"));
    bgLab->SetTextAlign(11);
    bgLab->SetTextSize(0.03);
    bgLab->SetTextColor(kGray + 3);
    bgLab->SetTextFont(62);
    bgLab->Draw();
    body->RedrawAxis();
  }

  double xLines = -1e9;
  for (double xl : {p.peak, p.direct, p.payload, showStage1 ? p.stage1Peak : -1.0})
  {
    xLines = std::max(xLines, xl);
  }
  if (multi)
  {
    for (int n = p.maxMip; n >= 1; --n)
    {
      TGraph *g = own(new TGraph());
      double xpk = p.lo;
      double ypk = 0.0;
      for (int i = 0; i < npts; ++i)
      {
        const double x = p.lo + (p.hi - p.lo) * i / (npts - 1);
        const double v = bw * sepd_fit_page_term(p, x, n);
        g->SetPoint(i, x, v);
        if (v > ypk)
        {
          ypk = v;
          xpk = x;
        }
      }
      g->SetLineColor(termColor[(n - 1) % 4]);
      g->SetLineWidth(2);
      g->Draw("L same");
      if (ypk > ymin * 3.0 && xpk < p.hi - 10.0)
      {
        const bool first = n == 1;
        const double xlab = first ? std::max(xpk, xLines) + 0.02 * (xhi - xlo) : xpk;
        const double ylab = first ? 0.5 * bw * sepd_fit_page_term(p, xlab, 1) : 0.35 * ypk;
        TLatex *lab = own(new TLatex(xlab, ylab, Form("%d MIP", n)));
        lab->SetTextAlign(first ? 13 : 21);
        lab->SetTextSize(0.035);
        lab->SetTextColor(termColor[(n - 1) % 4]);
        lab->SetTextFont(62);
        lab->Draw();
      }
    }
  }

  const double ytop = 1.6 * ymax;
  auto vline = [&](double x, int col, int sty, int wid)
  {
    if (!(x > xlo && x < xhi))
    {
      return;
    }
    TLine *l = own(new TLine(x, ymin * 14.0, x, ytop));
    l->SetLineColor(col);
    l->SetLineStyle(sty);
    l->SetLineWidth(wid);
    l->Draw();
  };
  if (showStage1)
  {
    vline(p.stage1Peak, colStage1, 7, 2);
  }
  if (p.direct > 0.0)
  {
    vline(p.direct, colDirect, 3, 3);
  }
  if (showPayload)
  {
    vline(p.payload, colPayload, 1, 2);
  }
  if (p.peak > 0.0)
  {
    vline(p.peak, colPeak, 10, 3);
  }

  h->Draw("E0 P same");
  if (fitted)
  {
    TGraph *tot = own(sepd_fit_page_curve(p, bw, 500));
    tot->SetLineColor(colTotal);
    tot->SetLineWidth(2);
    tot->Draw("L same");
  }

  tx.SetTextFont(62);
  tx.SetTextSize(0.04);
  tx.DrawLatex(xt, 0.95, where.c_str());
  tx.DrawLatex(xt, 0.89, where2.c_str());
  tx.SetTextFont(42);
  tx.SetTextSize(0.034);
  double yt = 0.81;
  auto line = [&](const std::string &s)
  {
    tx.DrawLatex(xt, yt, s.c_str());
    yt -= 0.055;
  };
  line("status " + p.status);
  if (p.jointCode > 0)
  {
    const char *why[5] = {"", "low statistics", "did not converge", "at parameter limit", "no mode"};
    line(Form("joint fit: %s", p.jointCode < 5 ? why[p.jointCode] : "failed"));
  }
  if (p.peak > 0.0)
  {
    line(Form("#color[%d]{1-MIP peak %.1f ADC}", colPeak, p.peak));
  }
  if (showPayload)
  {
    line(Form("#color[%d]{payload %.1f ADC}", colPayload, p.payload));
  }
  if (p.direct > 0.0)
  {
    line(Form("#color[%d]{direct peak %.1f ADC}", colDirect, p.direct));
  }
  if (showStage1)
  {
    line(Form("#color[%d]{stage-1 peak %.1f ADC}", colStage1, p.stage1Peak));
  }
  yt -= 0.02;
  if (fitted)
  {
    line(Form("MPV %.1f ADC", p.mpv));
    line(Form("#sigma_{L} %.1f, #sigma_{G} %.1f ADC", p.sigmaL, p.sigmaG));
    if (multi)
    {
      line(Form("occupancy #mu = %.2f", p.occupancy));
    }
    line(Form("#chi^{2}/ndf = %.2f", p.chi2ndf));
    line(Form("fit range [%.0f, %.0f] ADC", p.lo, p.hi));
  }
  else
  {
    line("no fit");
  }
  line(Form("entries %.0f", hist->GetEntries()));

  c->Print(target.c_str());
  c->Clear();
}

#endif
