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

libsepdmipfit_la_SOURCES = \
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
  -lcdbobjects \
  -lffamodules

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

clean-local:
	rm -f $(BUILT_SOURCES)
