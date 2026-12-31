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
  libHijingCaloEtWeight_io.la \
  libHijingCaloEtWeight.la

pkginclude_HEADERS = \
  HijingCaloEtWeightInfo.h \
  HijingCaloEtWeightInfov1.h \
  HijingCaloEtWeightReco.h

ROOTDICTS = \
  HijingCaloEtWeightInfo_Dict.cc \
  HijingCaloEtWeightInfov1_Dict.cc

pcmdir = $(libdir)
nobase_dist_pcm_DATA = \
  HijingCaloEtWeightInfo_Dict_rdict.pcm \
  HijingCaloEtWeightInfov1_Dict_rdict.pcm

libHijingCaloEtWeight_io_la_SOURCES = \
  $(ROOTDICTS)

libHijingCaloEtWeight_io_la_LIBADD = \
  -lphool

libHijingCaloEtWeight_la_SOURCES = \
  HijingCaloEtWeightReco.cc

libHijingCaloEtWeight_la_LIBADD = \
  libHijingCaloEtWeight_io.la \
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
testexternals_io_LDADD = libHijingCaloEtWeight_io.la

testexternals_SOURCES = testexternals.cc
testexternals_LDADD = libHijingCaloEtWeight.la

testexternals.cc:
	echo "//*** this is a generated file. Do not commit, do not edit" > $@
	echo "int main()" >> $@
	echo "{" >> $@
	echo "  return 0;" >> $@
	echo "}" >> $@

clean-local:
	rm -f *Dict* $(BUILT_SOURCES) *.pcm
