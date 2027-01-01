#ifndef MBD_MBDCALIB_H
#define MBD_MBDCALIB_H

#include "MbdDefs.h"
#include "MbdGeom.h"

#ifndef ONLINE
#include <fun4all/Fun4AllBase.h>
#include <phool/recoConsts.h>
#endif


#include <array>
#include <vector>
#include <map>
#include <string>
#include <string_view>
#include <memory>

class TTree;
class TGraph;
class TNamed;
class CDBInterface;

class MbdCalib 
{
 public:
  MbdCalib();

  // MbdCalib(MbdCalib &other) = delete;
  // void operator=(const MbdCalib &) = delete;

  virtual ~MbdCalib() {}

  float get_qgain(const int ipmt) const { return _qfit_mpv[ipmt]; }
  float get_ttgain(const int ipmt) const { return _ttgain_mean[ipmt]; }
  float get_tt0(const int ipmt) const { return _ttfit_t0mean[ipmt]; }
  float get_tq0(const int ipmt) const { return _tqfit_t0mean[ipmt]; }
  float get_t0corr() const { return _t0corrmean; }
  float get_ped(const int ifeech) const { return _pedmean[ifeech]; }
  float get_pederr(const int ifeech) const { return _pedmeanerr[ifeech]; }
  float get_pedrms(const int ifeech) const { return _pedsigma[ifeech]; }
  float get_pedrmserr(const int ifeech) const { return _pedsigmaerr[ifeech]; }
  int   get_sampmax(const int ifeech) const { return _sampmax[ifeech]; }
  int   get_status(const int ifeech) const { return _mbdstatus[ifeech]; }

  float get_pileup(const int ifeech, const int ipar) const
  {
    int chtype = (ifeech / 8) % 2;  // 0=T-ch, 1=Q-ch

    if (ipar==0)
    {
      return _pileup_p0[ifeech];
    }
    else if (ipar==1)
    {
      return _pileup_p1[ifeech];
    }
    else if (ipar==2)
    {
      return _pileup_p2[ifeech];
    }
    else if (ipar==3 && chtype==0)
    {
      return _pileup_p1err[ifeech];
    }
    else if (ipar==4 && chtype==0)
    {
      return _pileup_p2err[ifeech];
    }

    return std::numeric_limits<float>::quiet_NaN();
  }

  void get_tcorr_range(const int ifeech, int& min, int& max, int& step);

  float get_tcorr(const int ifeech, const int tdc) const {
    if ( _tcorr_y_interp[ifeech].empty() )
    {
      return std::numeric_limits<float>::quiet_NaN();  // no calib, so no time
    }
    if (tdc<0)
    {
      //std::cout << "bad tdc " << ifeech << " " << tdc << std::endl;
      return _tcorr_y_interp[ifeech][0];
    }
    if (tdc>=_tcorr_maxrange[ifeech])
    {
      //std::cout << "bad tdc " << ifeech << " " << tdc << " " << _tcorr_maxrange[ifeech] << std::endl;
      return _tcorr_y_interp[ifeech][_tcorr_maxrange[ifeech]-1];
    }
    //std::cout << "aaa " << _tcorr_y_interp[ifeech].size() << std::endl;
    return _tcorr_y_interp[ifeech][tdc];
  }

  float get_scorr(const int ifeech, const int adc) const {
    if ( _scorr_y_interp[ifeech].size() == 0 ) return 0.; // return 0 if calib doesn't exist
    if (adc<0)
    {
      //std::cout << "bad adc " << ifeech << " " << adc << std::endl;
      return _scorr_y_interp[ifeech][0];
    }
    if (adc>=_scorr_maxrange[ifeech])
    {
      //std::cout << "high adc " << ifeech << " " << adc << std::endl;
      return _scorr_y_interp[ifeech][_scorr_maxrange[ifeech]-1];
    }
    return _scorr_y_interp[ifeech][adc];
  }

  float get_trms(const int ifeech, const int adc) const {
    if ( _trms_y_interp[ifeech].size() == 0 ) return 0.; // return 0 if calib doesn't exist
    if (adc<0)
    {
      //std::cout << "bad adc " << ifeech << " " << adc << std::endl;
      return _trms_y_interp[ifeech][0];
    }
    if (adc>=_trms_maxrange[ifeech])
    {
      //std::cout << "high adc " << ifeech << " " << adc << std::endl;
      return _trms_y_interp[ifeech][_trms_maxrange[ifeech]-1];
    }
    return _trms_y_interp[ifeech][adc];
  }

  std::vector<float> get_shape(const int ifeech) const { return _shape_y[ifeech]; }
  std::vector<float> get_sherr(const int ifeech) const { return _sherr_yerr[ifeech]; }

  float get_threshold(const int pmtch, const int rel_or_abs = 0);

  TGraph *get_lut_graph(const int pmtch, std::string_view type);

  void set_sampmax(const int ifeech, const int val) { _sampmax[ifeech] = val; }
  void set_status(const int ifeech, const int val) { _mbdstatus[ifeech] = val; }
  void set_ped(const int ifeech, const float m, const float merr, const float s, const float serr);
  void set_pileup(const int ifeech, const int ipar, const float val);
  void set_ttgain(const int ipmt, const float val) { _ttgain_mean[ipmt] = val; }
  void set_tt0(const int ipmt, const float t0) { _ttfit_t0mean[ipmt] = t0; }
  void set_tq0(const int ipmt, const float t0) { _tqfit_t0mean[ipmt] = t0; }

  int Download_Gains(const std::string& dbase_location);
  int Download_TTGain(const std::string& dbase_location);
  int Download_TQT0(const std::string& dbase_location);
  int Download_TTT0(const std::string& dbase_location);
  int Download_T0Corr(const std::string& dbase_location);
  int Download_Ped(const std::string& dbase_location);
  int Download_SampMax(const std::string& dbase_location);
  int Download_Status(const std::string& dbase_location);
  int Download_Shapes(const std::string& dbase_location);
  int Download_TimeCorr(const std::string& dbase_location);
  int Download_SlewCorr(const std::string& dbase_location);
  int Download_TimeRMS(const std::string& dbase_location);
  int Download_Pileup(const std::string& dbase_location);
  int Download_Thresholds(const std::string& dbase_location);
  int Download_All();

#ifndef ONLINE
  int Write_CDB_SampMax(const std::string& dbfile);
  int Write_CDB_Status(const std::string& dbfile);
  int Write_CDB_TTGain(const std::string& dbfile);
  int Write_CDB_TTT0(const std::string& dbfile);
  int Write_CDB_TQT0(const std::string& dbfile);
  int Write_CDB_T0Corr(const std::string& dbfile);
  int Write_CDB_Ped(const std::string& dbfile);
  int Write_CDB_Shapes(const std::string& dbfile);
  int Write_CDB_TimeCorr(const std::string& dbfile);
  int Write_CDB_SlewCorr(const std::string& dbfile);
  int Write_CDB_TimeRMS(const std::string& dbfile);
  int Write_CDB_Gains(const std::string& dbfile);
  int Write_CDB_Pileup(const std::string& dbfile);
  int Write_CDB_Thresholds(const std::string& dbfile);
  int Write_CDB_All();
#endif

  int Write_SampMax(const std::string& dbfile);
  int Write_Status(const std::string& dbfile);
  int Write_TTGain(const std::string& dbfile);
  int Write_TQT0(const std::string& dbfile);
  int Write_TTT0(const std::string& dbfile);
  int Write_T0Corr(const std::string& dbfile);
  int Write_Ped(const std::string& dbfile);
  int Write_TimeCorr(const std::string& dbfile);
  int Write_SlewCorr(const std::string& dbfile);
  int Write_Gains(const std::string& dbfile);
  int Write_Pileup(const std::string& dbfile);
  int Write_Thresholds(const std::string& dbfile);
  int Write_All();

  void Reset_TQT0();
  void Reset_TTT0();
  void Reset_TTGain();
  void Reset_T0Corr();
  void Reset_Ped();
  void Reset_Gains();
  void Reset_Pileup();
  void Reset_Thresholds();

  void Update_TQT0(const float dz, const float dt = 0.); // update with new z-vertex, t0
  void Update_TTT0(const float dz, const float dt = 0.);

  // void Dump_to_file(const std::string& what = "ALL");

#ifndef ONLINE
  void Save_CDB_URL();
#endif

  void SetRawDstFlag(const int r) { _rawdstflag = r; }
  void SetFitsOnly(const int f) { _fitsonly = f; }

  void Reset();
  // void Print(Option_t* option) const;

  int  Verbosity()            { return _verbose; }
  void Verbosity(const int v) { _verbose = v; }

 private:
#ifndef ONLINE
  CDBInterface* _cdb{nullptr};
  recoConsts* _rc{nullptr};
  std::map<std::string, std::string> _cdb_urls;
#endif

  std::unique_ptr<MbdGeom> _mbdgeom{nullptr};

  int _status{0};
  int _verbose{0};
  int _rawdstflag{0};  // dst with raw container
  int _fitsonly{0};    // stop reco after waveform fits (for DST_CALOFIT pass)
  // int          _run_number {0};
  // uint64_t     _timestamp {0};
  std::string _dbfilename;

  // Assumes Landau fit
  std::array<float, MbdDefs::MBD_N_PMT> _qfit_integ{};
  std::array<float, MbdDefs::MBD_N_PMT> _qfit_mpv{};
  std::array<float, MbdDefs::MBD_N_PMT> _qfit_sigma{};
  std::array<float, MbdDefs::MBD_N_PMT> _qfit_integerr{};
  std::array<float, MbdDefs::MBD_N_PMT> _qfit_mpverr{};
  std::array<float, MbdDefs::MBD_N_PMT> _qfit_sigmaerr{};
  std::array<float, MbdDefs::MBD_N_PMT> _qfit_chi2ndf{};

  // TDC gain, time channels
  std::array<float, MbdDefs::MBD_N_PMT> _ttgain_mean{};
  std::array<float, MbdDefs::MBD_N_PMT> _ttgain_meanerr{};
  std::array<float, MbdDefs::MBD_N_PMT> _ttgain_sigma{};
  std::array<float, MbdDefs::MBD_N_PMT> _ttgain_sigmaerr{};

  // T0 offsets, time channels
  std::array<float, MbdDefs::MBD_N_PMT> _ttfit_t0mean{};
  std::array<float, MbdDefs::MBD_N_PMT> _ttfit_t0meanerr{};
  std::array<float, MbdDefs::MBD_N_PMT> _ttfit_t0sigma{};
  std::array<float, MbdDefs::MBD_N_PMT> _ttfit_t0sigmaerr{};

  // T0 offsets, charge channels
  std::array<float, MbdDefs::MBD_N_PMT> _tqfit_t0mean{};
  std::array<float, MbdDefs::MBD_N_PMT> _tqfit_t0meanerr{};
  std::array<float, MbdDefs::MBD_N_PMT> _tqfit_t0sigma{};
  std::array<float, MbdDefs::MBD_N_PMT> _tqfit_t0sigmaerr{};

  // Overall T0 offset
  Float_t _t0corrmean{ 0. };
  Float_t _t0corrmeanerr{ 0. };
  std::array<float, MbdDefs::MBD_N_ARMS> _t0corr_fitmean{};
  std::array<float, MbdDefs::MBD_N_ARMS> _t0corr_fitmeanerr{};
  std::array<float, MbdDefs::MBD_N_ARMS> _t0corr_fitsigma{};
  std::array<float, MbdDefs::MBD_N_ARMS> _t0corr_fitsigmaerr{};
  std::array<float, MbdDefs::MBD_N_ARMS> _t0corr_hmean{};
  std::array<float, MbdDefs::MBD_N_ARMS> _t0corr_hmeanerr{};
  std::array<float, MbdDefs::MBD_N_ARMS> _t0corr_hstddev{};
  std::array<float, MbdDefs::MBD_N_ARMS> _t0corr_hstddeverr{};

  // Pedestals
  std::array<float, MbdDefs::MBD_N_FEECH> _pedmean{};
  std::array<float, MbdDefs::MBD_N_FEECH> _pedmeanerr{};
  std::array<float, MbdDefs::MBD_N_FEECH> _pedsigma{};
  std::array<float, MbdDefs::MBD_N_FEECH> _pedsigmaerr{};

  // SampMax (Peak of waveform)
  std::array<int, MbdDefs::MBD_N_FEECH> _sampmax{};

  // Status (MBD Channel Status)
  std::array<int, MbdDefs::MBD_N_FEECH> _mbdstatus{};

  // Pileup waveform correction
  std::array<float, MbdDefs::MBD_N_FEECH> _pileup_p0{};
  std::array<float, MbdDefs::MBD_N_FEECH> _pileup_p0err{};
  std::array<float, MbdDefs::MBD_N_FEECH> _pileup_p1{};
  std::array<float, MbdDefs::MBD_N_FEECH> _pileup_p1err{};
  std::array<float, MbdDefs::MBD_N_FEECH> _pileup_p2{};
  std::array<float, MbdDefs::MBD_N_FEECH> _pileup_p2err{};
  std::array<float, MbdDefs::MBD_N_FEECH> _pileup_chi2ndf{};

  // Waveform Template
  int do_templatefit{0};
  std::array<int, MbdDefs::MBD_N_FEECH>   _shape_npts{};      // num points in template
  std::array<float, MbdDefs::MBD_N_FEECH> _shape_minrange{};  // in template units (samples)
  std::array<float, MbdDefs::MBD_N_FEECH> _shape_maxrange{};  // in template units (samples)
  std::array<std::vector<float>, MbdDefs::MBD_N_FEECH> _shape_y{};

  std::array<int, MbdDefs::MBD_N_FEECH>   _sherr_npts{};      // num points in template
  std::array<float, MbdDefs::MBD_N_FEECH> _sherr_minrange{};  // in template units (samples)
  std::array<float, MbdDefs::MBD_N_FEECH> _sherr_maxrange{};  // in template units (samples)
  std::array<std::vector<float>, MbdDefs::MBD_N_FEECH> _sherr_yerr{};

  // Fine Timing Corrections
  std::array<int, MbdDefs::MBD_N_FEECH>   _tcorr_npts{};      // num points in timing corr
  std::array<float, MbdDefs::MBD_N_FEECH> _tcorr_minrange{};  // in units (delta-TDC)
  std::array<float, MbdDefs::MBD_N_FEECH> _tcorr_maxrange{};  // in units (detta-TDC)
  std::array<std::vector<float>, MbdDefs::MBD_N_FEECH> _tcorr_y{};
  std::array<std::vector<float>, MbdDefs::MBD_N_FEECH> _tcorr_y_interp{}; // interpolated tcorr

  // Slew Correction
  std::array<int, MbdDefs::MBD_N_FEECH>   _scorr_npts{};      // num points in slew corr
  std::array<float, MbdDefs::MBD_N_FEECH> _scorr_minrange{};  // in units (delta-TDC)
  std::array<float, MbdDefs::MBD_N_FEECH> _scorr_maxrange{};  // in units (detta-TDC)
  std::array<std::vector<float>, MbdDefs::MBD_N_FEECH> _scorr_y{};
  std::array<std::vector<float>, MbdDefs::MBD_N_FEECH> _scorr_y_interp{}; // interpolated scorr

  // Time Resolution vs ADC
  std::array<int, MbdDefs::MBD_N_FEECH>   _trms_npts{};       // num points in trms
  std::array<float, MbdDefs::MBD_N_FEECH> _trms_minrange{};   // in units (delta-TDC)
  std::array<float, MbdDefs::MBD_N_FEECH> _trms_maxrange{};   // in units (detta-TDC)
  std::array<std::vector<float>, MbdDefs::MBD_N_FEECH> _trms_y{};
  std::array<std::vector<float>, MbdDefs::MBD_N_FEECH> _trms_y_interp{}; // interpolated trms

  // Thresolds
  std::array<float, MbdDefs::MBD_N_PMT> _thresh_mean{};
  std::array<float, MbdDefs::MBD_N_PMT> _thresh_meanerr{};
  std::array<float, MbdDefs::MBD_N_PMT> _thresh_width{};
  std::array<float, MbdDefs::MBD_N_PMT> _thresh_widtherr{};
  std::array<float, MbdDefs::MBD_N_PMT> _thresh_eff{};
  std::array<float, MbdDefs::MBD_N_PMT> _thresh_efferr{};
  std::array<float, MbdDefs::MBD_N_PMT> _thresh_chi2ndf{};
};

#endif  // MBD_MBDCALIB_H
