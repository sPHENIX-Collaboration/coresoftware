##############################################
# please add new classes/includes/everything else in alphabetical order

AUTOMAKE_OPTIONS = foreign subdir-objects

EXTRA_DIST = README_GARFIELD_TRANSPORT.md

AM_CXXFLAGS = `geant4-config --cflags`

lib_LTLIBRARIES = \
  libg4tpc.la

AM_CPPFLAGS = \
  -I$(includedir) \
  -isystem$(OFFLINE_MAIN)/include \
  -isystem$(ROOTSYS)/include

AM_LDFLAGS = \
  -L$(libdir) \
  -L$(OFFLINE_MAIN)/lib

libg4tpc_la_LIBADD = \
  -lPHGarfield \
  -lTpcForwardTransport \
  -lphfield \
  -lphool \
  -lcdbobjects \
  -lg4detectors \
  -lg4tracking_io \
  -lphg4hit \
  -lphparameter \
  -ltrack \
  -ltrackbase_historic_io \
  -ltpc_io

pkginclude_HEADERS = \
  PHG4TpcCentralMembrane.h \
  TpcClusterBuilder.h \
  PHG4TpcDigitizer.h \
  PHG4TpcDirectLaser.h \
  PHG4TpcDistortion.h \
  PHG4TpcElectronDrift.h \
  PHG4TpcGarfieldTransport.h \
  PHG4TpcEndCapSubsystem.h \
  PHG4TpcPadBaselineShift.h \
  PHG4TpcPadPlane.h \
  PHG4TpcPadPlaneReadout.h \
  PHG4TpcSubsystem.h

noinst_HEADERS = \
  TpcPrimaryIonizationModel.h

libg4tpc_la_SOURCES = \
  PHG4TpcCentralMembrane.cc \
  TpcClusterBuilder.cc \
  PHG4TpcDetector.cc \
  PHG4TpcDigitizer.cc \
  PHG4TpcDirectLaser.cc \
  PHG4TpcDisplayAction.cc \
  PHG4TpcDistortion.cc \
  PHG4TpcElectronDrift.cc \
  PHG4TpcGarfieldTransport.cc \
  PHG4TpcEndCapDetector.cc \
  PHG4TpcEndCapDisplayAction.cc \
  PHG4TpcEndCapSteppingAction.cc \
  PHG4TpcEndCapSubsystem.cc \
  PHG4TpcPadBaselineShift.cc \
  PHG4TpcPadPlane.cc \
  PHG4TpcPadPlaneReadout.cc \
  PHG4TpcSteppingAction.cc \
  PHG4TpcSubsystem.cc \
  TpcPrimaryIonizationModel.cc

check_PROGRAMS = test_PHG4TpcGarfieldLut
TESTS = $(check_PROGRAMS)

test_PHG4TpcGarfieldLut_SOURCES = tests/test_PHG4TpcGarfieldLut.cc
test_PHG4TpcGarfieldLut_LDADD = libg4tpc.la -lTpcForwardTransportTools -lTpcForwardTransport -lPHGarfield
test_PHG4TpcGarfieldLut_LDFLAGS = $(AM_LDFLAGS) `root-config --libs`

################################################
# linking tests

noinst_PROGRAMS = \
  testexternals

BUILT_SOURCES = testexternals.cc

testexternals_SOURCES = testexternals.cc
testexternals_LDADD = libg4tpc.la

testexternals.cc:
	echo "//*** this is a generated file. Do not commit, do not edit" > $@
	echo "int main()" >> $@
	echo "{" >> $@
	echo "  return 0;" >> $@
	echo "}" >> $@

clean-local:
	rm -f $(BUILT_SOURCES)
