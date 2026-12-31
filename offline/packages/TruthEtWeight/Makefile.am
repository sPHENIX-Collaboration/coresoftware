AUTOMAKE_OPTIONS = foreign

AM_CPPFLAGS = \
  -I$(includedir) \
  -isystem$(OFFLINE_MAIN)/include \
  -isystem$(ROOTSYS)/include

AM_LDFLAGS = \
  -L$(libdir) \
  -L$(OFFLINE_MAIN)/lib \
  -L$(OFFLINE_MAIN)/lib64

lib_LTLIBRARIES = \
  libTruthEtWeight_io.la \
  libTruthEtWeight.la

pkginclude_HEADERS = \
  TruthEtWeightInfo.h \
  TruthEtWeightInfov1.h \
  TruthEtWeightReco.h

ROOTDICTS = \
  TruthEtWeightInfo_Dict.cc \
  TruthEtWeightInfov1_Dict.cc

pcmdir = $(libdir)
nobase_dist_pcm_DATA = \
  TruthEtWeightInfo_Dict_rdict.pcm \
  TruthEtWeightInfov1_Dict_rdict.pcm

libTruthEtWeight_io_la_SOURCES = \
  $(ROOTDICTS)

libTruthEtWeight_io_la_LIBADD = \
  -lphool

libTruthEtWeight_la_SOURCES = \
  TruthEtWeightReco.cc

libTruthEtWeight_la_LIBADD = \
  libTruthEtWeight_io.la \
  -lphool \
  -lSubsysReco \
  -lfun4all \
  -lffaobjects \
  -lphg4hit

# Rule for generating table CINT dictionaries.
%_Dict.cc: %.h %LinkDef.h
	rootcint -f $@ @CINTDEFS@ $(DEFAULT_INCLUDES) $(AM_CPPFLAGS) $^

#just to get the dependency
%_Dict_rdict.pcm: %_Dict.cc ;

################################################
# linking tests
BUILT_SOURCES = testexternals.cc

noinst_PROGRAMS = \
  testexternals_io \
  testexternals

testexternals_io_SOURCES = testexternals.cc
testexternals_io_LDADD = libTruthEtWeight_io.la

testexternals_SOURCES = testexternals.cc
testexternals_LDADD = libTruthEtWeight.la

testexternals.cc:
	echo "//*** this is a generated file. Do not commit, do not edit" > $@
	echo "int main()" >> $@
	echo "{" >> $@
	echo "  return 0;" >> $@
	echo "}" >> $@

clean-local:
	rm -f *Dict* $(BUILT_SOURCES) *.pcm
