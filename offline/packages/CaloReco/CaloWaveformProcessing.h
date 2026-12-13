#ifndef CALORECO_CALOWAVEFORMPROCESSING_H
#define CALORECO_CALOWAVEFORMPROCESSING_H

#include <fun4all/SubsysReco.h>

#include <array>
#include <map>
#include <string>
#include <vector>

class CaloWaveformFitting;

class CaloWaveformProcessing : public SubsysReco
{
 public:
  enum process
  {
    NONE = 0,
    TEMPLATE = 1,
    ONNX = 2,
    FAST = 3,
    NYQUIST = 4,
    TEMPLATE_NOSAT = 5,
    FUNCFIT = 6,
  };

  CaloWaveformProcessing() = default;
  ~CaloWaveformProcessing() override;

  void set_processing_type(CaloWaveformProcessing::process modelno)
  {
    m_processingtype = modelno;
    return;
  }

  CaloWaveformProcessing::process get_processing_type()
  {
    return m_processingtype;
  }

  void set_template_file(const std::string &template_input_file)
  {
    m_template_input_file = template_input_file;
    return;
  }

  void set_template_name(const std::string &template_name)
  {
    m_template_name = template_name;
    return;
  }
  void set_model_file(const std::string &model_name)
  {
    m_model_name = model_name;
    return;
  }

  void set_nthreads(int nthreads);

  int get_nthreads();

  void set_softwarezerosuppression(bool usezerosuppression, int softwarezerosuppression)
  {
    _nsoftwarezerosuppression = softwarezerosuppression;
    _bdosoftwarezerosuppression = usezerosuppression;
  }
  void set_timeFitLim(float low, float high)
  {
    m_setTimeLim = true;
    m_timeLim_low = low;
    m_timeLim_high = high;
    return;
  }

  void set_bitFlipRecovery(bool dobitfliprecovery)
  {
    _dobitfliprecovery = dobitfliprecovery;
  }

  // Functional fit options: 0 = PowerLawExp, 1 = PowerLawDoubleExp
  void set_funcfit_type(int type)
  {
    _funcfit_type = type;
  }

  void set_powerlaw_params(double power, double decay)
  {
    _powerlaw_power = power;
    _powerlaw_decay = decay;
  }

  void set_doubleexp_params(double power, double peaktime1, double peaktime2, double ratio)
  {
    _doubleexp_power = power;
    _doubleexp_peaktime1 = peaktime1;
    _doubleexp_peaktime2 = peaktime2;
    _doubleexp_ratio = ratio;
  }

  // FermiExp only: fixed decay time per channel, see CaloWaveformFitting::set_fixed_tau
  void set_fixed_tau(const std::map<int, double> &fixtau)
  {
    _fixtau = fixtau;
  }

  // funcfit pile-up check, see CaloWaveformFitting::set_pileup_check
  void set_pileup_check(float minheight, float frac = 0.05, float floor = 20, int mode = 0)
  {
    _pileup_minheight = minheight;
    _pileup_frac = frac;
    _pileup_floor = floor;
    _pileup_mode = mode;
  }

  std::vector<std::vector<float>> process_waveform(std::vector<std::vector<float>> waveformvector);
  std::vector<std::vector<float>> calo_processing_ONNX(const std::vector<std::vector<float>> &chnlvector);

  void initialize_processing();

  // onnx options
  void set_onnx_factor(const int i, const double val) { m_Onnx_factor.at(i) = val; }
  void set_onnx_offset(const int i, const double val) { m_Onnx_offset.at(i) = val; }

 private:
  CaloWaveformFitting *m_Fitter{nullptr};

  CaloWaveformProcessing::process m_processingtype{CaloWaveformProcessing::TEMPLATE};
  int _nthreads{1};
  int _nzerosuppresssamples{2};

  int _nsoftwarezerosuppression{40};
  bool _bdosoftwarezerosuppression{false};
  bool _dobitfliprecovery{false};

  std::string m_template_input_file;
  std::string url_template;
  std::string m_template_name{"NONE"};

  bool m_setTimeLim{false};
  bool _maxsoftwarezerosuppression{false};
  float m_timeLim_low{-3.0};
  float m_timeLim_high{4.0};

  std::string url_onnx;
  std::string m_model_name{"CEMC_ONNX"};
  std::array<double, 4> m_Onnx_factor{std::numeric_limits<double>::quiet_NaN(), std::numeric_limits<double>::quiet_NaN(), std::numeric_limits<double>::quiet_NaN(), std::numeric_limits<double>::quiet_NaN()};
  std::array<double, 4> m_Onnx_offset{std::numeric_limits<double>::quiet_NaN(), std::numeric_limits<double>::quiet_NaN(), std::numeric_limits<double>::quiet_NaN(), std::numeric_limits<double>::quiet_NaN()};

  // Functional fit parameters
  int _funcfit_type{1};  // 0 = PowerLawExp, 1 = PowerLawDoubleExp
  double _powerlaw_power{4.0};
  double _powerlaw_decay{1.5};
  double _doubleexp_power{2.0};
  double _doubleexp_peaktime1{5.0};
  double _doubleexp_peaktime2{5.0};
  double _doubleexp_ratio{0.3};
  std::map<int, double> _fixtau;
  float _pileup_minheight{0};
  float _pileup_frac{0.05};
  float _pileup_floor{20};
  int _pileup_mode{0};
};

#endif
