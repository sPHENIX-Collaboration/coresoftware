AUTOMAKE_OPTIONS = foreign

lib_LTLIBRARIES = libsepdmipfill.la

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
  SEpdMipEventSelect.h

ROOTDICTS = \
  sepdmipfill_Dict.cc

pcmdir = $(libdir)
nobase_dist_pcm_DATA = \
  sepdmipfill_Dict_rdict.pcm

libsepdmipfill_la_SOURCES = \
  $(ROOTDICTS) \
  SEpdMipCalib.cc \
  SEpdMipEventSelect.cc

libsepdmipfill_la_LDFLAGS = \
  -L$(libdir) \
  -L$(OFFLINE_MAIN)/lib \
  `root-config --libs`

libsepdmipfill_la_LIBADD = \
  -lphool \
  -lSubsysReco \
  -lfun4all \
  -lNoRootEvent \
  -lepd \
  -lcalo_io \
  -lcentrality_io \
  -lffarawobjects \
  -lglobalvertex \
  -lmbd

################################################
# linking tests

BUILT_SOURCES = testexternals.cc

noinst_PROGRAMS = \
  testexternals_sepdmipfill

testexternals_sepdmipfill_SOURCES = testexternals.cc
testexternals_sepdmipfill_LDADD = libsepdmipfill.la

testexternals.cc:
	echo "//*** this is a generated file. Do not commit, do not edit" > $@
	echo "int main()" >> $@
	echo "{" >> $@
	echo "  return 0;" >> $@
	echo "}" >> $@

################################################
# Rule for generating ROOT dictionary

sepdmipfill_Dict.cc: SEpdMipCalib.h SEpdMipEventSelect.h SEpdMipFillLinkDef.h
	rootcint -f $@ $(DEFAULT_INCLUDES) $(AM_CPPFLAGS) $^

#just to get the dependency
sepdmipfill_Dict_rdict.pcm: sepdmipfill_Dict.cc ;

clean-local:
	rm -f *Dict* $(BUILT_SOURCES) *.pcm
