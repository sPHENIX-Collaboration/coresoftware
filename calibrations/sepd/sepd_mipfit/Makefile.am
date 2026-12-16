AUTOMAKE_OPTIONS = foreign

lib_LTLIBRARIES = libsepdmipfit.la

AM_CPPFLAGS = \
  -I$(includedir) \
  -I$(OFFLINE_MAIN)/include \
  -isystem$(ROOTSYS)/include

AM_LDFLAGS = \
  -L$(libdir) \
  -L$(OFFLINE_MAIN)/lib \
  -L$(OFFLINE_MAIN)/lib64

pkginclude_HEADERS = \
  SEpdMipFitter.h \
  SEpdDirectPeak.h \
  SEpdFitPage.h \
  SEpdJointFit.h \
  SEpdLangauMode.h \
  SEpdPeakFind.h

ROOTDICTS = \
  sepdmipfit_Dict.cc

pcmdir = $(libdir)
nobase_dist_pcm_DATA = \
  sepdmipfit_Dict_rdict.pcm

libsepdmipfit_la_SOURCES = \
  $(ROOTDICTS) \
  SEpdMipFitter.cc

libsepdmipfit_la_LDFLAGS = \
  -L$(libdir) \
  -L$(OFFLINE_MAIN)/lib \
  `root-config --libs` \
  -lSpectrum

libsepdmipfit_la_LIBADD = \
  -lphool \
  -lSubsysReco \
  -lfun4all \
  -lepd \
  -lcalo_io \
  -lcdbobjects

################################################
# linking tests

BUILT_SOURCES = testexternals.cc

noinst_PROGRAMS = \
  testexternals_sepdmipfit

testexternals_sepdmipfit_SOURCES = testexternals.cc
testexternals_sepdmipfit_LDADD = libsepdmipfit.la

testexternals.cc:
	echo "//*** this is a generated file. Do not commit, do not edit" > $@
	echo "int main()" >> $@
	echo "{" >> $@
	echo "  return 0;" >> $@
	echo "}" >> $@

################################################
# Rule for generating ROOT dictionary

sepdmipfit_Dict.cc: SEpdMipFitter.h SEpdMipFitLinkDef.h
	rootcint -f $@ $(DEFAULT_INCLUDES) $(AM_CPPFLAGS) $^

#just to get the dependency
sepdmipfit_Dict_rdict.pcm: sepdmipfit_Dict.cc ;

clean-local:
	rm -f *Dict* $(BUILT_SOURCES) *.pcm
