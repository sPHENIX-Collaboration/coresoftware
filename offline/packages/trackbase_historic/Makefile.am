##############################################
# please add new classes in alphabetical order

AUTOMAKE_OPTIONS = foreign

# list of shared libraries to produce
lib_LTLIBRARIES = \
  libtrackbase_historic_io.la \
  libtrackbase_historic.la

AM_CPPFLAGS = \
  -I$(includedir) \
  -isystem$(OFFLINE_MAIN)/include  \
  -isystem$(ROOTSYS)/include \
  -isystem$(OPT_SPHENIX)/include

AM_LDFLAGS = \
  -L$(libdir) \
  -L$(OFFLINE_MAIN)/lib \
  -L$(OFFLINE_MAIN)/lib64 \
  -L$(ROOTSYS)/lib

pkginclude_HEADERS = \
  ActsTransformations.h \
  TrackSeed.h \
  TrackSeed_v1.h \
  TrackSeed_v2.h \
  TrackSeed_v3.h \
  SvtxTrackSeed_v1.h \
  SvtxTrackSeed_v2.h \
  SvtxTrackSeed_v3.h \
  TrackSeed_FastSim_v1.h \
  TrackSeed_FastSim_v2.h \
  TrackSeedContainer.h \
  TrackSeedContainer_v1.h \
  TrackSeedHelper.h \
  PHG4ParticleSvtxMap.h \
  PHG4ParticleSvtxMap_v1.h \
  SvtxPHG4ParticleMap.h \
  SvtxPHG4ParticleMap_v1.h \
  SvtxTrack.h \
  SvtxTrack_v1.h \
  SvtxTrack_v2.h \
  SvtxTrack_v3.h \
  SvtxTrack_v4.h \
  SvtxTrack_v5.h \
  SvtxTrack_v6.h \
  SvtxTrack_v7.h \
  SvtxTrack_FastSim.h \
  SvtxTrack_FastSim_v1.h \
  SvtxTrack_FastSim_v2.h \
  SvtxTrack_FastSim_v3.h \
  SvtxAlignmentStateMap.h \
  SvtxAlignmentStateMap_v1.h \
  SvtxTrackMap.h \
  SvtxTrackMap_v1.h \
  SvtxTrackMap_v2.h \
  SvtxTrackCaloClusterMap.h \
  SvtxTrackCaloClusterMap_v1.h \
  SvtxAlignmentState.h \
  SvtxAlignmentState_v1.h \
  SvtxTrackState.h \
  SvtxTrackState_v1.h \
  SvtxTrackState_v2.h \
  SvtxTrackState_v3.h \
  TrackAnalysisUtils.h \
  SvtxTrackInfo.h \
  SvtxTrackInfo_v1.h \
  SvtxTrackInfo_v2.h \
  SvtxTrackInfo_v3.h \
  TrackInfoContainer.h \
  TrackInfoContainer_v1.h \
  TrackInfoContainer_v2.h \
  TrackInfoContainer_v3.h \
  TrackStateInfo.h \
  TrackStateInfo_v1.h \
  WeightedTrack.h \
  WeightedTrackZeroField.h \
  WeightedTrackMap.h

ROOTDICTS = \
  TrackSeed_Dict.cc \
  TrackSeed_v1_Dict.cc \
  TrackSeed_v2_Dict.cc \
  TrackSeed_v3_Dict.cc \
  SvtxTrackSeed_v1_Dict.cc \
  SvtxTrackSeed_v2_Dict.cc \
  SvtxTrackSeed_v3_Dict.cc \
  TrackSeed_FastSim_v1_Dict.cc \
  TrackSeed_FastSim_v2_Dict.cc \
  TrackSeedContainer_Dict.cc \
  TrackSeedContainer_v1_Dict.cc \
  PHG4ParticleSvtxMap_Dict.cc \
  PHG4ParticleSvtxMap_v1_Dict.cc \
  SvtxPHG4ParticleMap_Dict.cc \
  SvtxPHG4ParticleMap_v1_Dict.cc \
  SvtxAlignmentState_Dict.cc \
  SvtxAlignmentState_v1_Dict.cc \
  SvtxTrack_Dict.cc \
  SvtxTrackState_Dict.cc \
  SvtxTrackState_v1_Dict.cc \
  SvtxTrackState_v2_Dict.cc \
  SvtxTrackState_v3_Dict.cc \
  SvtxTrack_v1_Dict.cc \
  SvtxTrack_v2_Dict.cc \
  SvtxTrack_v3_Dict.cc \
  SvtxTrack_v4_Dict.cc \
  SvtxTrack_v5_Dict.cc \
  SvtxTrack_v6_Dict.cc \
  SvtxTrack_v7_Dict.cc \
  SvtxTrack_FastSim_Dict.cc \
  SvtxTrack_FastSim_v1_Dict.cc \
  SvtxTrack_FastSim_v2_Dict.cc \
  SvtxTrack_FastSim_v3_Dict.cc \
  SvtxAlignmentStateMap_Dict.cc \
  SvtxAlignmentStateMap_v1_Dict.cc \
  SvtxTrackMap_Dict.cc \
  SvtxTrackMap_v1_Dict.cc \
  SvtxTrackMap_v2_Dict.cc \
  SvtxTrackCaloClusterMap_Dict.cc \
  SvtxTrackCaloClusterMap_v1_Dict.cc \
  SvtxTrackInfo_Dict.cc \
  SvtxTrackInfo_v1_Dict.cc \
  SvtxTrackInfo_v2_Dict.cc \
  SvtxTrackInfo_v3_Dict.cc \
  TrackInfoContainer_Dict.cc \
  TrackInfoContainer_v1_Dict.cc \
  TrackInfoContainer_v2_Dict.cc \
  TrackInfoContainer_v3_Dict.cc \
  TrackStateInfo_Dict.cc \
  TrackStateInfo_v1_Dict.cc \
  WeightedTrack_Dict.cc \
  WeightedTrackZeroField_Dict.cc \
  WeightedTrackMap_Dict.cc

pcmdir = $(libdir)
# more elegant way to create pcm files (without listing them)
nobase_dist_pcm_DATA = $(ROOTDICTS:.cc=_rdict.pcm)

libtrackbase_historic_la_SOURCES = \
  ActsTransformations.cc \
  TrackAnalysisUtils.cc \
  TrackSeedHelper.cc

# sources for io library
libtrackbase_historic_io_la_SOURCES = \
  $(ROOTDICTS) \
  TrackSeed.cc \
  TrackSeed_v1.cc \
  TrackSeed_v2.cc \
  TrackSeed_v3.cc \
  SvtxTrackSeed_v1.cc \
  SvtxTrackSeed_v2.cc \
  SvtxTrackSeed_v3.cc \
  TrackSeed_FastSim_v1.cc \
  TrackSeed_FastSim_v2.cc \
  TrackSeedContainer.cc \
  TrackSeedContainer_v1.cc \
  PHG4ParticleSvtxMap.cc \
  PHG4ParticleSvtxMap_v1.cc \
  SvtxPHG4ParticleMap.cc \
  SvtxPHG4ParticleMap_v1.cc \
  SvtxAlignmentState.cc \
  SvtxAlignmentState_v1.cc \
  SvtxTrackState_v1.cc \
  SvtxTrackState_v2.cc \
  SvtxTrackState_v3.cc \
  SvtxTrack.cc \
  SvtxTrack_v1.cc \
  SvtxTrack_v2.cc \
  SvtxTrack_v3.cc \
  SvtxTrack_v4.cc \
  SvtxTrack_v5.cc \
  SvtxTrack_v6.cc \
  SvtxTrack_v7.cc \
  SvtxTrack_FastSim.cc \
  SvtxTrack_FastSim_v1.cc \
  SvtxTrack_FastSim_v2.cc \
  SvtxTrack_FastSim_v3.cc \
  SvtxAlignmentStateMap.cc \
  SvtxAlignmentStateMap_v1.cc \
  SvtxTrackMap.cc \
  SvtxTrackMap_v1.cc \
  SvtxTrackMap_v2.cc \
  SvtxTrackCaloClusterMap.cc \
  SvtxTrackCaloClusterMap_v1.cc \
  SvtxTrackInfo_v1.cc \
  SvtxTrackInfo_v2.cc \
  SvtxTrackInfo_v3.cc \
  TrackInfoContainer_v1.cc \
  TrackInfoContainer_v2.cc \
  TrackInfoContainer_v3.cc \
  TrackStateInfo_v1.cc \
  WeightedTrack.cc \
  WeightedTrackZeroField.cc \
  WeightedTrackMap.cc

# dependency on libtrack.so breaks the io only library concept
libtrackbase_historic_io_la_LIBADD = \
  -lphool \
  -ltrack_io

libtrackbase_historic_la_LIBADD = \
  libtrackbase_historic_io.la \
  -ltrack \
  -ltpc

# Rule for generating table CINT dictionaries.
%_Dict.cc: %.h %LinkDef.h
	rootcint -f $@ @CINTDEFS@ $(DEFAULT_INCLUDES) $(AM_CPPFLAGS) $^

#just to get the dependency
%_Dict_rdict.pcm: %_Dict.cc ;



################################################
# linking tests

BUILT_SOURCES = testexternals.cc

noinst_PROGRAMS = \
  testexternals_trackbase_historic_io \
  testexternals_trackbase_historic

testexternals_trackbase_historic_io_SOURCES = testexternals.cc
testexternals_trackbase_historic_io_LDADD = libtrackbase_historic_io.la

testexternals_trackbase_historic_SOURCES = testexternals.cc
testexternals_trackbase_historic_LDADD = libtrackbase_historic.la

testexternals.cc:
	echo "//*** this is a generated file. Do not commit, do not edit" > $@
	echo "int main()" >> $@
	echo "{" >> $@
	echo "  return 0;" >> $@
	echo "}" >> $@

################################################

clean-local:
	rm -f *Dict* $(BUILT_SOURCES) *.pcm

