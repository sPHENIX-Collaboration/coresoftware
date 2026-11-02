AUTOMAKE_OPTIONS = foreign

lib_LTLIBRARIES = libsepdmipcalib.la

AM_CPPFLAGS = \
  -I$(includedir) \
  -I$(OFFLINE_MAIN)/include \
  -isystem$(ROOTSYS)/include

AM_LDFLAGS = \
  -L$(libdir) \
  -L$(OFFLINE_MAIN)/lib \
  -L$(OFFLINE_MAIN)/lib64

pkginclude_HEADERS = \
  SEpdMipCalib.h \
  SEpdMipFitter.h \
  SEpdMipValidator.h \
  SEpdSlopeRescue.h \
  SEpdLangauMode.h \
  SEpdJointFit.h \
  SEpdDirectPeak.h \
  SEpdFitPage.h \
  SEpdRingModel.h \
  SEpdRescueCore.h \
  SEpdPeakFind.h

ROOTDICTS = \
  sepdmipcalib_Dict.cc

pcmdir = $(libdir)
nobase_dist_pcm_DATA = \
  sepdmipcalib_Dict_rdict.pcm

libsepdmipcalib_la_SOURCES = \
  $(ROOTDICTS) \
  SEpdMipCalib.cc \
  SEpdMipFitter.cc \
  SEpdMipValidator.cc \
  SEpdSlopeRescue.cc

libsepdmipcalib_la_LDFLAGS = \
  -L$(libdir) \
  -L$(OFFLINE_MAIN)/lib \
  `root-config --libs` \
  -lRooFit -lRooFitCore -lSpectrum

libsepdmipcalib_la_LIBADD = \
  -lphool \
  -lSubsysReco \
  -lfun4all \
  -lNoRootEvent \
  -lepd \
  -lcalo_io \
  -lcentrality_io \
  -lffarawobjects \
  -lglobalvertex \
  -lmbd \
  -lcdbobjects \
  -lffamodules

################################################
# linking tests

BUILT_SOURCES = testexternals.cc

noinst_PROGRAMS = \
  testexternals_sepdmipcalib

testexternals_sepdmipcalib_SOURCES = testexternals.cc
testexternals_sepdmipcalib_LDADD = libsepdmipcalib.la

testexternals.cc:
	echo "//*** this is a generated file. Do not commit, do not edit" > $@
	echo "int main()" >> $@
	echo "{" >> $@
	echo "  return 0;" >> $@
	echo "}" >> $@

################################################
# Rule for generating ROOT dictionary

sepdmipcalib_Dict.cc: SEpdMipCalib.h SEpdMipFitter.h SEpdMipValidator.h SEpdSlopeRescue.h SEpdMipCalibLinkDef.h
	rootcint -f $@ $(DEFAULT_INCLUDES) $(AM_CPPFLAGS) $^

#just to get the dependency
sepdmipcalib_Dict_rdict.pcm: sepdmipcalib_Dict.cc ;

clean-local:
	rm -f *Dict* $(BUILT_SOURCES) *.pcm
